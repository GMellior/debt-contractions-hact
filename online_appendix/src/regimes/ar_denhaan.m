function DH = ar_denhaan(plm,Sim,spath,P,t0)
% den Haan (2010) accuracy test (Online Appendix Section 7.2): iterate the perceived law of motion
% along the realized regimes from the simulated (K, x) at step t0, never resetting it to the
% simulated values, and compare with the KFE simulation
% Errors in K in % of K; errors in x in percentage points

dt = P.num.dt;
nT = numel(spath);
if nargin<5 || isempty(t0)
    t0 = round(P.num.burn/dt)+1;
end
Kt       = Sim.K(t0);
mt       = Sim.m(t0);
Ktil     = nan(nT+1,1);
mtil     = nan(nT+1,1);
Ktil(t0) = Kt;
mtil(t0) = mt;
for t=t0:nT
    [kd,md]   = ar_plm_eval(plm,Kt,mt,spath(t));
    Kt        = Kt + dt*kd;
    mt        = mt + dt*md;
    Ktil(t+1) = Kt;
    mtil(t+1) = mt;
end
k        = t0:nT+1;
eK       = 100*abs(log(Ktil(k))-log(Sim.K(k)));
DH.maxK  = max(eK);
DH.meanK = mean(eK);
if ~strcmp(plm.spec,'K')
    em       = 100*abs(mtil(k)-Sim.m(k));
    DH.maxm  = max(em);
    DH.meanm = mean(em);
else
    DH.maxm  = NaN;
    DH.meanm = NaN;
end

% One-step-ahead errors, for comparison
[kd,~]   = ar_plm_eval(plm,Sim.K(1:nT),Sim.m(1:nT),spath);
Kone     = Sim.K(1:nT) + dt*kd;
e1       = 100*abs(log(Kone(t0:nT))-log(Sim.K(t0+1:nT+1)));
DH.max1  = max(e1);
DH.mean1 = mean(e1);
DH.Ktil  = Ktil;
DH.mtil  = mtil;
DH.t0    = t0;

end
