function V = ar_validation(P,G,SS,epsr,spec,Kgrid,xgrid,tag,PFf,out_dir,resume)
% Rare-switch check (Online Appendix Section 7.2): with both switching rates equal to epsr, the
% response to a tightening should approach the perfect-foresight transition of the paper
% (PFf, on the same 0.05-year step). The economy starts at the deterministic loose steady state
% and the regime path is tight for 600 years, then loose for 600 years. The law of motion is
% estimated on that whole path
% Saves out_dir/S7_2_val_<tag>.mat

fval = fullfile(out_dir,sprintf('S7_2_val_%s.mat',tag));
if resume && isfile(fval)
    L = load(fval,'V');
    V = L.V;
    return
end
spells      = [600 600];
P.reg.lam   = [epsr epsr];
P.agg.spec  = spec;
P.agg.Kgrid = Kgrid(:);
P.agg.mgrid = xgrid(:);
dt          = P.num.dt;
n1          = round(spells(1)/dt);
n2          = round(spells(2)/dt);
spath       = [2*ones(n1,1); ones(n2,1)];
g0          = SS.R0.mass_nodes;
P.num.burn  = 0;
knots       = [];
if any(strcmp(spec,{'Kpw','Kpwm'}))
    knots = Kgrid(:);
end
nr        = size(ar_regs(3.7,0.4,spec,knots),2);
plm.spec  = spec;
plm.knots = knots;
plm.bK    = zeros(nr,2);
plm.bm    = zeros(nr,2);
opts.sel  = true(n1+n2,1);
opts.ckpt = fullfile(out_dir,sprintf('S7_2_ckpt_val_%s.mat',tag));
fprintf('\nSection 7.2: rare-switch check %s, eps = %.0e, law of motion %s, nK=%d (dK=%.4f), nx=%d\n', ...
        tag,epsr,spec,numel(Kgrid),Kgrid(2)-Kgrid(1),max(1,numel(xgrid)))
Sol = ar_solve(P,G,spath,g0,plm,opts);

% Compare the tight spell with perfect foresight
t    = Sol.Sim.t(1:n1+1);
Kpf  = interp1(PFf.Time,PFf.K,t);
mpf  = interp1(PFf.Time,PFf.m,t);
mleg = Sol.Sim.xall(1:n1+1,strcmp(Sol.Sim.xnames,'m'));      % mass below -0.5, whatever the second state
eK   = 100*abs(log(Sol.Sim.K(1:n1+1))-log(Kpf));
em   = 100*abs(mleg-mpf);

V.eps       = epsr;
V.spec      = spec;
V.xname     = Sol.Sim.xname;
V.Kgrid     = Kgrid;
V.t         = t;
V.K         = Sol.Sim.K(1:n1+1);
V.m         = mleg;
V.Kpf       = Kpf;
V.mpf       = mpf;
V.maxeK     = max(eK);
V.maxem     = max(em);
V.converged = Sol.converged;
V.iters     = Sol.iters;
V.DH        = rmfield(Sol.DH,{'Ktil','mtil'});
V.plm       = Sol.plm;
V.hist      = Sol.hist;
fprintf('Converged %d (%d iterations). Over %d years: max |dlog K| %.4f%%, max |d mass below -0.5| %.4f pp\n', ...
        Sol.converged,Sol.iters,spells(1),V.maxeK,V.maxem)
save(fval,'V');
if isfile(opts.ckpt)
    delete(opts.ckpt);
end

end
