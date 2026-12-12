function RS = ar_risky(Sol,PFf)
% Risky loose steady state and crunch responses of a converged solution (Online Appendix Section 7.2)
% Risky loose steady state: the economy stays loose for 1500 years, from the deterministic
% loose steady state, while households still expect crunches. Responses from that distribution:
% staying loose (counterfactual), a crunch that never ends and a crunch that ends after five
% years, in 100*(log K - log K_counterfactual). The perfect-foresight response (PFf) is
% against the deterministic loose steady state

P   = Sol.P;
G   = Sol.G;
SS  = Sol.SS;
AG  = Sol.AG;
dt  = P.num.dt;
bb  = G.bb(:);
[W,xn] = ar_moment_weights(G);
iD  = strcmp(xn,'debt');
im  = strcmp(xn,'m');
st  = @(g) [bb'*g, g'*W(:,iD), g'*W(:,im), sum(g(bb<0))];      % K, D, mass below -0.5, debtors
rK  = @(K) P.par.alpha*P.par.Aprod*(K/P.inc.avgZ).^(P.par.alpha-1)-P.par.delta;
vis = [Sol.sel; false];
Kr  = [min(Sol.Sim.K(vis)) max(Sol.Sim.K(vis))];
xr  = [min(Sol.Sim.m(vis)) max(Sol.Sim.m(vis))];

% Risky loose steady state
nL       = round(1500/dt);
SimL     = ar_simulate(P,G,AG,Sol.H,ones(nL,1),SS.R0.mass_nodes);
RS.g_rss = SimL.g_end;
RS.rss_L = st(SimL.g_end);
RS.det_L = st(SS.R0.mass_nodes);
RS.r     = [rK(RS.det_L(1)) rK(RS.rss_L(1))];
RS.dK    = 100*(RS.rss_L(1)/RS.det_L(1)-1);    % % above the deterministic steady state
RS.visited = [Kr xr];

% Responses from the risky loose steady state
nH = round(50/dt);
n5 = round(5/dt);
gL = SimL.g_end;
cf = ar_simulate(P,G,AG,Sol.H,ones(nH,1),gL);
pm = ar_simulate(P,G,AG,Sol.H,2*ones(nH,1),gL);
c5 = ar_simulate(P,G,AG,Sol.H,[2*ones(n5,1); ones(nH-n5,1)],gL);
RS.t        = cf.t;
RS.irf_perm = 100*(log(pm.K)-log(cf.K));
RS.irf_c5   = 100*(log(c5.K)-log(cf.K));
RS.cf_drift = 100*max(abs(log(cf.K/cf.K(1))));
ok          = pm.K>=Kr(1) & pm.K<=Kr(2) & pm.m>=xr(1) & pm.m<=xr(2);
ok(1)       = true;
RS.perm_exit = RS.t(max(1,find(~ok,1)-1));
if all(ok)
    RS.perm_exit = RS.t(end);
end
RS.irf_pf = 100*log(interp1(PFf.Time,PFf.K,RS.t)/PFf.K(1));

end
