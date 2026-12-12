function Sol = ar_solve(P,G,spath,g0,plm,opts)
% Krusell-Smith fixed point on the perceived law of motion (Online Appendix Section 7.2)
%   1. HJB on (b, z, K, x, s), given the perceived drifts at the aggregate nodes
%   2. KFE simulation along the regime path, on the fixed wealth grid
%   3. OLS re-estimation of the law of motion, by regime
%   4. damped update, until the perceived drifts along the simulated path change by less
%      than P.num.plm_tol
% opts.sel    : steps used in the regressions (default: after the burn-in)
% opts.Vguess : initial value function
% opts.ckpt   : checkpoint file. After every iteration the law of motion, the value function
%               and the history are saved there; if the file exists and belongs to the same
%               problem, the loop resumes from it

if nargin<6
    opts = struct;
end
if ~isfield(opts,'verbose')
    opts.verbose = true;
end
if ~isfield(opts,'sel')
    opts.sel = [];
end
if ~isfield(opts,'Vguess')
    opts.Vguess = [];
end
if ~isfield(opts,'ckpt')
    opts.ckpt = '';
end
if ~isfield(plm,'knots')
    plm.knots = [];
end
AG  = ar_agg_grid(P);
nT  = numel(spath);
dt  = P.num.dt;
sel = opts.sel;
if isempty(sel)
    sel = ((1:nT)'>round(P.num.burn/dt));
end
V    = opts.Vguess;
hist = [];

% Signature of the problem, so that a checkpoint of another problem is never resumed
sig = [G.I, G.Nz, AG.nK, AG.nm, P.reg.lam, P.reg.stil, nT, dt, sum(spath), sum(spath.*(1:nT)'), ...
       sum(AG.Kgrid), sum(AG.mgrid,'omitnan'), size(plm.bK,1), double(plm.spec)*(1:numel(plm.spec))'];
it0      = 0;
telapsed = 0;
if ~isempty(opts.ckpt) && isfile(opts.ckpt)
    C = load(opts.ckpt);
    if isfield(C,'sig') && isequal(size(C.sig),size(sig)) && max(abs(C.sig-sig))<1e-9
        plm      = C.plm;
        V        = C.V;
        hist     = C.hist;
        it0      = C.it;
        telapsed = C.telapsed;
        fprintf('Resuming from %s after iteration %d\n',opts.ckpt,it0)
    else
        fprintf('%s belongs to another problem: starting afresh\n',opts.ckpt)
    end
end

tstart    = tic;
converged = false;
it        = it0;
for it=it0+1:P.num.plm_maxit
    [Kd,md]   = ar_plm_eval(plm,AG.Knode,AG.mnode,1);
    [Kd2,md2] = ar_plm_eval(plm,AG.Knode,AG.mnode,2);
    Kd        = [Kd Kd2];
    md        = [md md2];
    H         = ar_hjb(P,G,AG,Kd,md,V);
    V         = H.V;
    Sim       = ar_simulate(P,G,AG,H,spath,g0);
    est       = ar_plm_fit(Sim,spath,P,plm.spec,sel,plm.knots);

    % Change of the perceived drifts along the simulated path
    k               = find(sel);
    [kd_old,md_old] = ar_plm_eval(plm,Sim.K(k),Sim.m(k),spath(k));
    [kd_new,md_new] = ar_plm_eval(est,Sim.K(k),Sim.m(k),spath(k));
    dist            = max([abs(kd_new-kd_old); abs(md_new-md_old)]);
    hist(it,:)      = [dist, min(Sim.K(k)), max(Sim.K(k)), min(Sim.m(k)), max(Sim.m(k)), Sim.nout, H.it]; %#ok<AGROW>
    if opts.verbose
        fprintf('Iteration %2d: change %.2e | K in [%.4f %.4f], x in [%.4f %.4f], steps off the grid %d | HJB iterations %d (%.0f s)\n', ...
                it,hist(it,:),telapsed+toc(tstart))
    end
    if dist<P.num.plm_tol
        % Final pass with the estimated law of motion
        converged = true;
        plm       = est;
        [Kd,md]   = ar_plm_eval(plm,AG.Knode,AG.mnode,1);
        [Kd2,md2] = ar_plm_eval(plm,AG.Knode,AG.mnode,2);
        H         = ar_hjb(P,G,AG,[Kd Kd2],[md md2],V);
        Sim       = ar_simulate(P,G,AG,H,spath,g0);
        est       = ar_plm_fit(Sim,spath,P,plm.spec,sel,plm.knots);
        break
    end
    plm.bK = (1-P.num.relax)*plm.bK + P.num.relax*est.bK;
    plm.bm = (1-P.num.relax)*plm.bm + P.num.relax*est.bm;
    if ~isempty(opts.ckpt)
        save_ckpt(opts.ckpt,sig,plm,V,hist,it,telapsed+toc(tstart));
    end
end
if ~converged && it==it0
    error('The checkpoint is already at plm_maxit: delete %s or raise P.num.plm_maxit',opts.ckpt)
end

Sol.plm       = plm;
Sol.est       = est;
Sol.H         = H;
Sol.Sim       = Sim;
Sol.AG        = AG;
Sol.hist      = hist;
Sol.converged = converged;
Sol.iters     = it;
Sol.time      = telapsed+toc(tstart);
Sol.sel       = sel;
Sol.DH        = ar_denhaan(plm,Sim,spath,P,find(sel,1));

end

function save_ckpt(f,sig,plm,V,hist,it,telapsed) %#ok<INUSL>
tmp = [f '.tmp.mat'];
save(tmp,'sig','plm','V','hist','it','telapsed','-v7.3');
movefile(tmp,f,'f');
end
