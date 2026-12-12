function Sol = ar_run_ks(P,G,SS,spec,Kgrid,xgrid,tag,out_dir,resume)
% Krusell-Smith fixed point with two credit regimes for one perceived law of motion
% (Online Appendix Section 7.2)
% spec  : law of motion (ar_regs.m); Kgrid, xgrid: aggregate grid (xgrid = [] for K only)
% P.agg.xname : second aggregate state ('m' or 'debt', ar_moment_weights.m)
% Saves out_dir/S7_2_sol_<tag>.mat. During the run, the loop checkpoints after every iteration
% to out_dir/S7_2_ckpt_<tag>.mat and resumes from it if interrupted

fsol = fullfile(out_dir,sprintf('S7_2_sol_%s.mat',tag));
if resume && isfile(fsol)
    L   = load(fsol,'Sol');
    Sol = L.Sol;
    return
end

P.agg.spec  = spec;
P.agg.Kgrid = Kgrid(:);
P.agg.mgrid = xgrid(:);
if ~isfield(P.agg,'xname')
    P.agg.xname = 'm';
end
nT    = round(P.num.Tsim/P.num.dt);
spath = ar_regime_path(P.reg.lam,P.num.dt,nT,1,P.num.seed);
g0    = SS.R0.mass_nodes;                           % deterministic loose steady state (burn-in discarded)
knots = [];
if any(strcmp(spec,{'Kpw','Kpwm'}))
    knots = Kgrid(:);
end
if strcmp(spec,'KDhat')
    knots = {Kgrid(:), xgrid(:)};
end
nr        = size(ar_regs(3.7,0.4,spec,knots),2);
plm.spec  = spec;
plm.knots = knots;
plm.bK    = zeros(nr,2);                            % initial guess: no drift
plm.bm    = zeros(nr,2);

fprintf('\nSection 7.2: %s, law of motion %s (second state %s), I=%d, nK=%d, nx=%d, lam=[%.4f %.4f], %d years, seed %d\n', ...
        tag,spec,P.agg.xname,G.I,numel(Kgrid),max(1,numel(xgrid)),P.reg.lam,P.num.Tsim,P.num.seed)
opts.ckpt = fullfile(out_dir,sprintf('S7_2_ckpt_%s.mat',tag));
Sol       = ar_solve(P,G,spath,g0,plm,opts);
Sol.P     = P;
Sol.G     = G;
Sol.SS    = SS;
Sol.spath = spath;
Sol.tag   = tag;
k         = [Sol.sel; false];
fprintf('Converged %d after %d iterations (%.0f s); R2 of dK/dt %.3f %.3f; den Haan max %.4f%%, mean %.4f%%; sd(log K) %.4f%%\n', ...
        Sol.converged,Sol.iters,Sol.time,Sol.est.R2K,Sol.DH.maxK,Sol.DH.meanK,100*std(log(Sol.Sim.K(k))))
Sol.H = rmfield(Sol.H,{'u'});
save(fsol,'Sol','-v7.3');
if isfile(opts.ckpt)
    delete(opts.ckpt);
end

end
