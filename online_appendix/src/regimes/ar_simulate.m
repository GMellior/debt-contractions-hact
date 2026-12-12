function S = ar_simulate(P,G,AG,H,spath,g0)
% KFE along a path of credit regimes on the fixed wealth grid (Online Appendix Section 7.2)
% Implicit Euler step with the household generator of regime spath(t):
%   g_{t+1} = sum_j w_j (I - dt A_{j,s}')^{-1} g_t,
% where j are the aggregate nodes around (K_t, x_t) and w_j the bilinear weights (as the
% mixing over K nodes in the Krusell-Smith code of Fernandez-Villaverde, Nuno and Hurtado 2023). The
% factorisations of the node generators are computed once. There is no regridding at a
% switch: at a tightening, the mass below -0.5 stays where it is and follows the extended
% state constraints

dt   = P.num.dt;
nT   = numel(spath);
I    = G.I;
Nz   = G.Nz;
M    = I*Nz;
NA   = AG.NA;
bb   = G.bb(:);
Az   = kron(P.inc.Aswitch0,speye(I));
[zi,zj,zv] = find(Az);
idx  = reshape(1:M,I,Nz);
iD   = idx(:);
iLr  = reshape(idx(2:I,:),[],1);
iUr  = reshape(idx(1:I-1,:),[],1);
rows = [iD; iLr; iUr; zi];
cols = [iD; iLr-1; iUr+1; zj];
Xs   = reshape(H.X,M,NA,2);
Ys   = reshape(H.Y,M,NA,2);
Zs   = reshape(H.Z,M,NA,2);
selL = reshape(idx(2:I,:),[],1);
selU = reshape(idx(1:I-1,:),[],1);
Ibig = speye(M);

% Moments of the distribution (all linear in g): ar_moment_weights.m. x is the second state
[Wx,xnames] = ar_moment_weights(G);
xname       = 'm';
if isfield(P.agg,'xname')
    xname = P.agg.xname;
end
ix        = find(strcmp(xnames,xname));
K         = zeros(nT+1,1);
m         = zeros(nT+1,1);
deb       = zeros(nT+1,1);
xall      = zeros(nT+1,numel(xnames));
g         = g0(:)/sum(g0(:));
xall(1,:) = g'*Wx;
K(1)      = bb'*g;
m(1)      = xall(1,ix);
deb(1)    = sum(g(bb<0));
nout      = 0;

% LU factorisations of I - dt A' at every aggregate node, by regime
LU = cell(NA,2);
for s=1:2
    for j=1:NA
        At      = sparse(cols,rows,[Ys(:,j,s); Xs(selL,j,s); Zs(selU,j,s); zv],M,M);
        LU{j,s} = decomposition(Ibig-dt*At,'lu');
    end
end

for t=1:nT
    s          = spath(t);
    [jj,ww,out] = agg_weights(AG,K(t),m(t));
    nout       = nout + out;
    gn         = zeros(M,1);
    for q=1:numel(jj)
        if ww(q)>0
            gn = gn + ww(q)*(LU{jj(q),s}\g);
        end
    end
    g           = gn;
    g           = max(g,0);
    g           = g/sum(g);
    xall(t+1,:) = g'*Wx;
    K(t+1)      = bb'*g;
    m(t+1)      = xall(t+1,ix);
    deb(t+1)    = sum(g(bb<0));
end

S.K       = K;
S.m       = m;
S.xname   = xname;
S.xall    = xall;
S.xnames  = xnames;
S.debtors = deb;
S.g_end   = g;
S.nout    = nout;
S.t       = (0:nT)'*dt;
S.spath   = spath;

end

function [jj,ww,out] = agg_weights(AG,K,m)
% Bilinear weights on the aggregate grid (constant outside it)
out          = 0;
[iK,wK,o1]   = lin1(AG.Kgrid,K);
out          = out+o1;
if AG.nm==1
    jj = [iK; iK+1];
    ww = [wK; 1-wK];
else
    [im,wm,o2] = lin1(AG.mgrid,m);
    out        = out+o2;
    nK         = AG.nK;
    jj         = [iK+nK*(im-1); iK+1+nK*(im-1); iK+nK*im; iK+1+nK*im];
    ww         = [wK*wm; (1-wK)*wm; wK*(1-wm); (1-wK)*(1-wm)];
end
end

function [i,w,out] = lin1(x,v)
n   = numel(x);
out = 0;
if v<=x(1)
    i   = 1;
    w   = 1;
    out = v<x(1)-1e-12;
    return
end
if v>=x(n)
    i   = n-1;
    w   = 0;
    out = v>x(n)+1e-12;
    return
end
i = find(x<=v,1,'last');
if i==n
    i = n-1;
end
w = (x(i+1)-v)/(x(i+1)-x(i));
end
