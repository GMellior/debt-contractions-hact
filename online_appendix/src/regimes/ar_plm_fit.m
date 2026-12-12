function est = ar_plm_fit(Sim,spath,P,spec,sel,knots)
% OLS of the simulated drifts on the regressors of the perceived law of motion, by regime
% (Online Appendix Section 7.2)
%   dK/dt = X(K,x) bK_s,  dx/dt = X(K,x) bm_s   (bm = 0 for the rules in K only)
% sel: steps used (default: after the burn-in)
% Piecewise-linear rules: knots with (almost) no data get their drift by linear extrapolation
% from the nearest two knots with data
% Nodal rule ('KDhat'): least squares on the tensor hat basis, with a small ridge pull (weight
% mu, in observations) toward the rule [1, log K, x, x log K] fitted on the same sample, so
% that nodes the simulation never comes near get that rule's value

dt = P.num.dt;
nT = numel(spath);
if nargin<5 || isempty(sel)
    sel = ((1:nT)'>round(P.num.burn/dt));
end
if nargin<6
    knots = [];
end
Kt   = Sim.K(1:nT);
mt   = Sim.m(1:nT);
dK   = diff(Sim.K)/dt;
dm   = diff(Sim.m)/dt;
X    = ar_regs(Kt,mt,spec,knots);
nr   = size(X,2);
usem = ~any(strcmp(spec,{'K','Kpw'}));
pw   = any(strcmp(spec,{'Kpw','Kpwm'}));

est.spec  = spec;
est.knots = knots;
est.bK    = zeros(nr,2);
est.bm    = zeros(nr,2);
est.R2K   = nan(1,2);
est.R2m   = nan(1,2);
est.nobs  = zeros(1,2);

if strcmp(spec,'KDhat')
    mu      = 1;
    [Kn,Dn] = ndgrid(knots{1},knots{2});
    for s=1:2
        k           = sel & spath==s;
        est.nobs(s) = sum(k);
        if sum(k)<=4
            continue
        end
        Xl                = ar_regs(Kt(k),mt(k),'Kmx');
        Xn                = ar_regs(Kn(:),Dn(:),'Kmx');
        Phi               = X(k,:);
        A                 = Phi'*Phi + mu*eye(nr);
        pK                = Xn*(Xl\dK(k));
        pm                = Xn*(Xl\dm(k));
        est.bK(:,s)       = A\(Phi'*dK(k) + mu*pK);
        est.bm(:,s)       = A\(Phi'*dm(k) + mu*pm);
        e                 = dK(k)-Phi*est.bK(:,s);
        est.R2K(s)        = 1-var(e)/var(dK(k));
        e                 = dm(k)-Phi*est.bm(:,s);
        est.R2m(s)        = 1-var(e)/var(dm(k));
        est.support(:,s)  = sum(Phi,1)';
    end
    return
end

for s=1:2
    k           = sel & spath==s;
    est.nobs(s) = sum(k);
    if sum(k)<=2
        continue
    end
    Xs   = X(k,:);
    cols = true(1,nr);
    if pw
        nk           = numel(knots);
        support      = sum(Xs(:,1:nk),1);
        cols(1:nk)   = support>1e-3*sum(k)/nk;              % knots with data
        if usem && (max(mt(k))-min(mt(k))<1e-6)
            cols(end) = false;
        end
    end
    b          = zeros(nr,1);
    b(cols)    = lsq(Xs(:,cols),dK(k));
    e          = dK(k)-Xs*b;
    est.R2K(s) = 1-var(e)/var(dK(k));
    if usem
        bm          = zeros(nr,1);
        bm(cols)    = lsq(Xs(:,cols),dm(k));
        e           = dm(k)-Xs*bm;
        est.R2m(s)  = 1-var(e)/var(dm(k));
    else
        bm = zeros(nr,1);
    end
    if pw
        b  = fill_knots(b,cols,knots);
        bm = fill_knots(bm,cols,knots);
    end
    est.bK(:,s) = b;
    est.bm(:,s) = bm;
end

end

function b = lsq(X,y)
if rank(X)<size(X,2)
    b = pinv(X)*y;
else
    b = X\y;
end
end

function b = fill_knots(b,cols,knots)
nk = numel(knots);
ok = find(cols(1:nk));
if numel(ok)<2 || numel(ok)==nk
    return
end
for i=find(~cols(1:nk))
    if i<ok(1)
        j = ok(1:2);
    elseif i>ok(end)
        j = ok(end-1:end);
    else
        j = [ok(find(ok<i,1,'last')) ok(find(ok>i,1,'first'))];
    end
    b(i) = b(j(1)) + (b(j(2))-b(j(1)))*(knots(i)-knots(j(1)))/(knots(j(2))-knots(j(1)));
end
end
