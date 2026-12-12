function H = ar_hjb(P,G,AG,Kd,md,Vguess)
% HJB on (b, z, K, x, s) given the perceived drifts Kd, md of the aggregate states at the
% aggregate nodes (NA x 2) (Online Appendix Section 7.2)
%
%   rho V_s = max_c u(c) + V_b S + sum_z' a_zz' (V(z')-V(z)) + Kd_s V_K + md_s V_x
%             + lam_s (V_s' - V_s)
%
% Both regimes share the wealth grid. Loose regime: state constraint S >= 0 at b(1) = -1.
% Tight regime: the extended state constraints S >= stil below -0.5 and S >= 0 at -0.5, with
% the upwind correction of the paper. The switching term couples V_1 and V_2 at the same grid
% point. The aggregate drifts are upwinded on the K and x grids. Implicit iteration with HJB equation step Delta
%
% Order of the states: b fastest, then z, then the aggregate node, then the regime

par = P.par;
num = P.num;
I   = G.I;
Nz  = G.Nz;
M   = I*Nz;
NA  = AG.NA;
NS  = 2;
N   = M*NA*NS;

% Prices at the aggregate nodes (they depend on K only)
Lz  = P.inc.avgZ;
Kn  = AG.Knode(:)';
r   = par.alpha*par.Aprod*(Kn/Lz).^(par.alpha-1)-par.delta;
w   = (1-par.alpha)*par.Aprod*(Kn/Lz).^par.alpha;
wz  = reshape(w,1,1,NA).*reshape(P.inc.z,1,Nz);
rb  = reshape(r,1,1,NA).*G.b;
res = wz + rb;                                      % I x Nz x NA
if any(res(:)<=0)
    error('Non-positive resources on the aggregate grid')
end
res = repmat(res,[1 1 1 NS]);

% Minimum drift by regime: stil below the tight limit, zero at the limit
desired                 = zeros(I,Nz,1,NS);
ibuy                    = G.ibuy;                   % [0, last grid point below -0.5]
desired(1:ibuy(2),:,1,2) = P.reg.stil;
imposed                 = min(desired,max(res-num.c_min,0));

% Constant part of the generator: income switching, aggregate drifts, regime switching
Az     = kron(P.inc.Aswitch0,speye(I));
T1     = agg_drift_matrix(AG,Kd(:,1),md(:,1));
T2     = agg_drift_matrix(AG,Kd(:,2),md(:,2));
lam    = P.reg.lam;
Tagg   = blkdiag(T1,T2) + kron([-lam(1) lam(1); lam(2) -lam(2)],speye(NA));
Aconst = kron(speye(NA*NS),Az) + kron(Tagg,speye(M));

% Sparse pattern of the wealth drift (block tridiagonal)
idx  = reshape(1:N,I,[]);
iD   = idx(:);
iLr  = reshape(idx(2:I,:),[],1);
iUr  = reshape(idx(1:I-1,:),[],1);
rows = [iD; iLr; iUr];
cols = [iD; iLr-1; iUr+1];
dbb  = G.dbgridb;
dbf  = G.dbgridf;
db   = diff(G.b);

if nargin<6 || isempty(Vguess)
    V = ((res.^(1-par.sigma)-par.constant)./(1-par.sigma))./par.rho;
else
    V = Vguess;
end
Ibig = speye(N);
err  = Inf;
for it=1:num.hjb_maxit
    [~,~,u,X,Y,Z] = policies(V);
    Xl  = X(2:I,:,:,:);
    Zu  = Z(1:I-1,:,:,:);
    A   = sparse(rows,cols,[Y(:);Xl(:);Zu(:)],N,N) + Aconst;
    B   = (par.rho+1/num.Delta)*Ibig - A;
    Vn  = reshape(B\(u(:)+V(:)/num.Delta),size(V));
    err = max(abs(Vn(:)-V(:)));
    V   = Vn;
    if err<num.hjb_tol
        break
    end
end
[c,sav,u,X,Y,Z] = policies(V);

H.V   = V;
H.c   = c;
H.sav = sav;
H.u   = u;
H.X   = X;
H.Y   = Y;
H.Z   = Z;
H.it  = it;
H.err = err;
H.r   = r;
H.w   = w;
H.Kd  = Kd;
H.md  = md;

    function [c,sav,u,X,Y,Z] = policies(V)
        Vbf              = zeros(size(V));
        Vbb              = zeros(size(V));
        dV               = diff(V,1,1)./db;
        Vbf(1:I-1,:,:,:) = dV;
        Vbf(I,:,:,:)     = res(I,:,:,:).^(-par.sigma);
        Vbb(2:I,:,:,:)   = dV;
        for s=1:NS
            ib = ibuy(s);
            bd = ib+1;
            if ib>0
                cc              = max(res(1:ib,:,:,s)-imposed(1:ib,:,:,s),1e-12);
                Vbb(1:ib,:,:,s) = cc.^(-par.sigma);
                Vbf(1:ib,:,:,s) = max(Vbf(1:ib,:,:,s),Vbb(1:ib,:,:,s));
            end
            Vbb(bd,:,:,s) = max(res(bd,:,:,s)-imposed(bd,:,:,s),1e-12).^(-par.sigma);
        end
        Vbf     = max(Vbf,1e-12);
        Vbb     = max(Vbb,1e-12);
        cf      = Vbf.^(-1/par.sigma);
        cb      = Vbb.^(-1/par.sigma);
        sf      = res-cf;
        sb      = res-cb;
        Hf      = (cf.^(1-par.sigma)-par.constant)./(1-par.sigma) + Vbf.*sf;
        Hb      = (cb.^(1-par.sigma)-par.constant)./(1-par.sigma) + Vbb.*sb;
        H0      = (res.^(1-par.sigma)-par.constant)./(1-par.sigma);
        Iunique = (sb<0).*(~(sf>0)) + (~(sb<0)).*(sf>0);
        Iboth   = (sb<0).*(sf>0);
        Ib      = Iunique.*(sb<0).*(Hb>H0) + Iboth.*(Hb>Hf).*(Hb>H0);
        If      = Iunique.*(sf>0).*(Hf>H0) + Iboth.*(Hf>Hb).*(Hf>H0);
        I0      = 1-Ib-If;
        c       = cf.*If + cb.*Ib + res.*I0;
        sav     = sb.*Ib + sf.*If;
        u       = (c.^(1-par.sigma)-par.constant)./(1-par.sigma);
        X       = -Ib.*sb./dbb;
        Y       = -If.*sf./dbf + Ib.*sb./dbb;
        Z       =  If.*sf./dbf;
    end
end

function T = agg_drift_matrix(AG,Kd,md)
% Upwind generator of the perceived aggregate dynamics on the (K, x) nodes. A drift that points
% out of the grid at a boundary node is set to zero
nK = AG.nK;
nm = AG.nm;
NA = AG.NA;
ri = [];
ci = [];
vi = [];
for j=1:NA
    iK = AG.iK(j);
    im = AG.im(j);
    if Kd(j)>0 && iK<nK
        a  = Kd(j)/(AG.Kgrid(iK+1)-AG.Kgrid(iK));
        ri = [ri j j];      %#ok<AGROW>
        ci = [ci j+1 j];    %#ok<AGROW>
        vi = [vi a -a];     %#ok<AGROW>
    elseif Kd(j)<0 && iK>1
        a  = -Kd(j)/(AG.Kgrid(iK)-AG.Kgrid(iK-1));
        ri = [ri j j];      %#ok<AGROW>
        ci = [ci j-1 j];    %#ok<AGROW>
        vi = [vi a -a];     %#ok<AGROW>
    end
    if nm>1
        if md(j)>0 && im<nm
            a  = md(j)/(AG.mgrid(im+1)-AG.mgrid(im));
            ri = [ri j j];      %#ok<AGROW>
            ci = [ci j+nK j];   %#ok<AGROW>
            vi = [vi a -a];     %#ok<AGROW>
        elseif md(j)<0 && im>1
            a  = -md(j)/(AG.mgrid(im)-AG.mgrid(im-1));
            ri = [ri j j];      %#ok<AGROW>
            ci = [ci j-nK j];   %#ok<AGROW>
            vi = [vi a -a];     %#ok<AGROW>
        end
    end
end
T = sparse(ri,ci,vi,NA,NA);
end
