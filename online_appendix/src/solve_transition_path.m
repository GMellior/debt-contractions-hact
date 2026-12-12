function R = solve_transition_path(Res0,ResT,Time,b_path,num,mode,verbose,vfloor,Kinit)
% Transition along a time path of the operative debt limit
% b_path(n) is the operative limit on the time interval [Time(n),Time(n+1))
% Grid points below b_path(n) are in the legacy region and drift up at least at \tilde{S}
%
% mode = "GE"  : general equilibrium
% mode = "PE"  : prices fixed at the initial steady state
% mode = "FIX" : prices given by num.r_path and num.w_path (one entry per interval)
%
% Optional inputs
% vfloor     : minimum drift at the operative limit itself (default 0, as in the paper)
% Kinit      : initial guess for the capital path (default: linear between the steady states)
% num.A_path : TFP on each time interval, for an unexpected TFP shock (default: Res0.Aprod)
% num.g0     : initial node masses (I x Nz or I*Nz x 1); the path then starts from this
%              distribution, with K(0) = sum(b*g0) (default: the initial steady state Res0)
%
% Outer GE loop: damped update Kguess = relax*Kguess + (1-relax)*K_t, or Anderson
% acceleration if num.accel = 'anderson'. The stopping rule is the same in both cases,
% max|Kguess(2:N)-K_t(2:N)| < num.transition_tol

if nargin<8 || isempty(vfloor)
    vfloor = zeros(numel(Time)-1,1);
end
if nargin<9
    Kinit = [];
end

mode         = upper(string(mode));
gridd        = Res0.gridd;
inc          = Res0.incproc;
par.sigma    = Res0.param.s;
par.alpha    = Res0.param.alpha;
par.constant = Res0.param.constant;
par.rho      = Res0.param.rho;
par.Aprod    = Res0.Aprod;
par.delta    = Res0.d;
I            = gridd.I;
Nz           = gridd.Nz;
MMu          = gridd.MMu;
N            = numel(Time)-1;
dt           = diff(Time);
Aswitch      = kron(inc.Aswitch0,speye(I));
D            = repmat(diff(gridd.b),1,Nz);
bT           = ResT.inpvec(2);
stil         = ResT.stil;
A_path       = par.Aprod*ones(N,1);
if isfield(num,'A_path') && ~isempty(num.A_path)
    A_path = num.A_path(:);
end
if numel(b_path)~=N
    error('b_path must have one entry per time interval')
end

% Last grid point below the operative limit on each interval
ibuy_n = zeros(N,1);
for n=1:N
    ib = find(gridd.b<b_path(n)-1e-12,1,'last');
    if isempty(ib)
        ib = 0;
    end
    ibuy_n(n) = ib;
end
legacyT = repmat(gridd.b<bT-1e-12,1,Nz);   % legacy region of the terminal limit

% Initial distribution and capital
mass_init = [];
K0        = Res0.K;
if isfield(num,'g0') && ~isempty(num.g0)
    mass_init = num.g0(:)./sum(num.g0,'all');
    K0        = sum(mass_init.*gridd.bb(:));
end

% Initial guess of the capital path
Kguess = linspace(K0,ResT.K,N+1)';
if ~isempty(Kinit) && numel(Kinit)==N+1 && all(isfinite(Kinit))
    Kguess = Kinit(:);
end
if mode=="PE" || mode=="FIX"
    Kguess(:) = K0;
    max_outer = 1;
else
    max_outer = num.transition_maxit;
end
Kguess(1)   = K0;
Kguess(end) = ResT.K;

% Anderson acceleration settings (memory aa_m, mixing aa_beta)
use_aa  = isfield(num,'accel') && strcmpi(num.accel,'anderson');
aa_m    = 5;
aa_beta = 0.5;
if isfield(num,'aa_m')
    aa_m = num.aa_m;
end
if isfield(num,'aa_beta')
    aa_beta = num.aa_beta;
end
Xh          = [];
Fh          = [];
best_conv   = Inf;
aa_restarts = 0;

% Sparse pattern of the generator: drift (block tridiagonal) and income switching
idx              = reshape(1:MMu,I,Nz);
iD               = idx(:);                         % diagonal
iLr              = reshape(idx(2:I,:),[],1);       % rows of the sub-diagonal entries (i,i-1)
iUr              = reshape(idx(1:I-1,:),[],1);     % rows of the super-diagonal entries (i,i+1)
[sw_i,sw_j,sw_v] = find(Aswitch);
rowsA            = [iD; iLr; iUr; sw_i];
colsA            = [iD; iLr-1; iUr+1; sw_j];
dbb              = repmat(gridd.dbgridb,1,Nz);
dbf              = repmat(gridd.dbgridf,1,Nz);
Ibig             = speye(MMu);

r_t          = zeros(N,1);
w_t          = zeros(N,1);
V_t          = zeros(I,Nz,N+1);
c_t          = zeros(I,Nz,N);
A_t          = cell(N,1);
V_t(:,:,N+1) = ResT.V;

for outer=1:max_outer

    %% Iterate on the HJB backwards
    for n=N:-1:1

        if mode=="PE"
            r_t(n) = Res0.r;
            w_t(n) = Res0.wage;
        elseif mode=="FIX"
            r_t(n) = num.r_path(n);
            w_t(n) = num.w_path(n);
        else
            Kn     = max(Kguess(n),1e-12);
            r_t(n) = par.alpha*A_path(n)*(Kn/inc.avgZ)^(par.alpha-1)-par.delta;
            w_t(n) = (1-par.alpha)*A_path(n)*(Kn/inc.avgZ)^par.alpha;
        end

        resources = repmat(w_t(n).*inc.z(:)',I,1) + r_t(n).*gridd.bb;
        if any(resources(:)<=0)
            error('Zero-drift consumption is non-positive during the transition')
        end
        Vnext = V_t(:,:,n+1);
        V     = Vnext;

        % Minimum drift in the legacy region and at the operative limit
        i_buy        = ibuy_n(n);
        boundary_idx = i_buy+1;
        desired      = zeros(I,Nz);
        if i_buy>0
            srow               = max(reshape(stil,1,[]),vfloor(n)).*ones(1,Nz);
            desired(1:i_buy,:) = repmat(srow,i_buy,1);
        end
        desired(boundary_idx,:) = vfloor(n);

        % Forward and backward derivatives
        Vbf          = zeros(I,Nz);
        Vbb          = zeros(I,Nz);
        Vbf(1:I-1,:) = (V(2:I,:)-V(1:I-1,:))./D;
        Vbf(I,:)     = resources(I,:).^(-par.sigma);
        Vbb(2:I,:)   = (V(2:I,:)-V(1:I-1,:))./D;

        % State constraints in the legacy region and at the operative limit
        imposed = min(desired,max(resources-num.c_min,0));
        if i_buy>0
            c_constraint   = max(resources(1:i_buy,:)-imposed(1:i_buy,:),1e-12);
            Vbb(1:i_buy,:) = c_constraint.^(-par.sigma);
            Vbf(1:i_buy,:) = max(Vbf(1:i_buy,:),Vbb(1:i_buy,:));
        end
        Vbb(boundary_idx,:) = max(resources(boundary_idx,:)-imposed(boundary_idx,:),1e-12).^(-par.sigma);
        if vfloor(n)>0
            Vbf(boundary_idx,:) = max(Vbf(boundary_idx,:),Vbb(boundary_idx,:));
        end

        % Candidate consumption and savings policies
        Vbf = max(Vbf,1e-12);
        Vbb = max(Vbb,1e-12);
        cf  = Vbf.^(-1/par.sigma);
        cb  = Vbb.^(-1/par.sigma);
        sf  = resources-cf;
        sb  = resources-cb;
        Hf  = (cf.^(1-par.sigma)-par.constant)./(1-par.sigma) + Vbf.*sf;
        Hb  = (cb.^(1-par.sigma)-par.constant)./(1-par.sigma) + Vbb.*sb;
        H0  = (resources.^(1-par.sigma)-par.constant)./(1-par.sigma);

        % Hamiltonian comparison
        Iunique = (sb<0).*(~(sf>0)) + (~(sb<0)).*(sf>0);
        Iboth   = (sb<0).*(sf>0);
        Ib      = Iunique.*(sb<0).*(Hb>H0) + Iboth.*(Hb>Hf).*(Hb>H0);
        If      = Iunique.*(sf>0).*(Hf>H0) + Iboth.*(Hf>Hb).*(Hf>H0);
        I0      = 1-Ib-If;
        c       = cf.*If + cb.*Ib + resources.*I0;
        u       = (c.^(1-par.sigma)-par.constant)./(1-par.sigma);

        % Infinitesimal generator and implicit step
        X          = -Ib.*sb./dbb;
        Y          = -If.*sf./dbf + Ib.*sb./dbb;
        Z          =  If.*sf./dbf;
        Xl         = X(2:I,:);
        Zu         = Z(1:I-1,:);
        A          = sparse(rowsA,colsA,[Y(:); Xl(:); Zu(:); sw_v],MMu,MMu);
        B          = (1/dt(n) + par.rho).*Ibig-A;
        V          = reshape(B\(u(:) + Vnext(:)./dt(n)),I,Nz);
        V_t(:,:,n) = V;
        c_t(:,:,n) = c;
        A_t{n}     = A;
    end

    %% KFE
    massnodes = zeros(MMu,N+1);
    if isempty(mass_init)
        mass0          = Res0.dens.*gridd.baydelta;
        massnodes(:,1) = mass0(:)./sum(mass0,'all');
    else
        massnodes(:,1) = mass_init;
    end
    K_t            = zeros(N+1,1);
    K_t(1)         = sum(massnodes(:,1).*gridd.bb(:));
    for n=1:N
        massnodes(:,n+1) = (speye(MMu)-dt(n).*A_t{n}')\massnodes(:,n);
        massnodes(:,n+1) = max(massnodes(:,n+1),0);
        massnodes(:,n+1) = massnodes(:,n+1)./sum(massnodes(:,n+1));
        K_t(n+1)         = sum(massnodes(:,n+1).*gridd.bb(:));
    end

    if mode=="PE" || mode=="FIX"
        conv = 0;
        break
    end

    conv = max(abs(Kguess(2:N)-K_t(2:N)));
    if verbose && (outer==1 || mod(outer,25)==0)
        fprintf('  GE iter %d: capital-path error %.3e\n',outer,conv)
    end
    if conv<num.transition_tol
        break
    end

    %% Update the capital path
    if ~use_aa
        Kguess(2:N) = num.relax.*Kguess(2:N) + (1-num.relax).*K_t(2:N);
    else
        % Anderson acceleration (type II) on x = Kguess(2:N)
        xk = Kguess(2:N);
        fk = K_t(2:N)-xk;
        if conv>3*best_conv && ~isempty(Xh)
            % Safeguard: restart with a damped step
            Xh          = [];
            Fh          = [];
            aa_restarts = aa_restarts+1;
            xnew        = num.relax.*xk + (1-num.relax).*K_t(2:N);
        else
            Xh = [Xh xk]; %#ok<AGROW>
            Fh = [Fh fk]; %#ok<AGROW>
            if size(Xh,2)>aa_m+1
                Xh = Xh(:,2:end);
                Fh = Fh(:,2:end);
            end
            if size(Xh,2)==1
                xnew = xk + aa_beta*fk;
            else
                dX   = diff(Xh,1,2);
                dF   = diff(Fh,1,2);
                gam  = dF\fk;
                xnew = xk + aa_beta*fk - (dX + aa_beta*dF)*gam;
            end
        end
        best_conv   = min(best_conv,conv);
        Kguess(2:N) = max(xnew,1e-6);
    end
    Kguess(1)   = K0;
    Kguess(end) = ResT.K;
end

%% Welfare: consumption-equivalent gains on impact (initial distribution)
m0              = reshape(massnodes(:,1),I,Nz);
V0              = Res0.V;
V1              = V_t(:,:,1);
ceg             = @(W1,W0) 100*((W1/W0)^(1/(1-par.sigma))-1);
R.CEG           = ceg(sum(m0(:).*V1(:)),sum(m0(:).*V0(:)));
R.CEG_z         = zeros(Nz,1);
for iz=1:Nz
    wz          = m0(:,iz)./sum(m0(:,iz));
    R.CEG_z(iz) = ceg(sum(wz.*V1(:,iz)),sum(wz.*V0(:,iz)));
end
mL              = m0.*legacyT;
mN              = m0.*(~legacyT);
R.CEG_legacy    = ceg(sum(mL(:).*V1(:))/sum(mL(:)),sum(mL(:).*V0(:))/sum(mL(:)));
R.CEG_nonlegacy = ceg(sum(mN(:).*V1(:))/sum(mN(:)),sum(mN(:).*V0(:))/sum(mN(:)));
StateCEG        = 100*((V1./V0).^(1/(1-par.sigma))-1);
R.share_gain    = sum(m0(StateCEG>0));
R.StateCEG      = StateCEG;

%% Aggregates along the path
legacy_mass   = zeros(N+1,1);
legacy_mass_z = zeros(N+1,Nz);
C_t           = zeros(N,1);
mass_L_t      = zeros(N,1);
for n=1:N+1
    legacy_mass(n)     = sum(massnodes(legacyT(:),n));
    mn                 = reshape(massnodes(:,n),I,Nz);
    legacy_mass_z(n,:) = sum(mn(legacyT(:,1),:),1);
end
for n=1:N
    cn          = c_t(:,:,n);
    C_t(n)      = sum(massnodes(:,n).*cn(:));
    mn          = reshape(massnodes(:,n+1),I,Nz);
    mass_L_t(n) = sum(mn(1:ibuy_n(n),:),'all');      % mass below the operative limit at the end of interval n
end

R.legacy_mass_z  = legacy_mass_z;
R.mass_L_t       = mass_L_t;
R.A_path         = A_path;
R.Time           = Time;
R.b_path         = b_path;
R.r_t            = r_t;
R.w_t            = w_t;
R.K_t            = K_t;
R.C_t            = C_t;
R.legacy_mass    = legacy_mass;
R.conv           = conv;
R.outer          = outer;
R.accel          = use_aa;
R.aa_restarts    = aa_restarts;
R.mode           = char(mode);
R.bT             = bT;
R.stil           = stil;
R.terminal_K_gap = K_t(end)-ResT.K;
R.r0             = Res0.r;
R.w0             = Res0.wage;

%% Ingredients of the price term of the welfare derivative (Online Appendix Section 6)
% Interval n uses prices r_t(n), w_t(n) and the distribution at its end:
% UB_n = sum_x m_{n+1}(x) u'(c_n(x)) b,  UZ_n = sum_x m_{n+1}(x) u'(c_n(x)) z
% Xi_n = r_K UB_n + w_K UZ_n,  r_K = (alpha-1)(r+delta)/K,  w_K = (1-alpha)(r+delta)/L
Lz     = inc.avgZ;
ZZ     = repmat(inc.z(:)',I,1);
R.UB_t = zeros(N,1);
R.UZ_t = zeros(N,1);
R.Xi_t = zeros(N,1);
for n=1:N
    mn1       = reshape(massnodes(:,n+1),I,Nz);
    up        = c_t(:,:,n).^(-par.sigma);
    R.UB_t(n) = sum(mn1.*up.*gridd.bb,'all');
    R.UZ_t(n) = sum(mn1.*up.*ZZ,'all');
    Kn        = Lz*((r_t(n)+par.delta)/(par.alpha*A_path(n)))^(1/(par.alpha-1));
    R.Xi_t(n) = (par.alpha-1)*(r_t(n)+par.delta)/Kn*R.UB_t(n) + (1-par.alpha)*(r_t(n)+par.delta)/Lz*R.UZ_t(n);
end
R.W1 = sum(m0(:).*V1(:));
R.W0 = sum(m0(:).*V0(:));

if verbose
    fprintf('Completed %s transition: CEG=% .5f%%, conv=%.3e, outer=%d\n', ...
            char(mode),R.CEG,conv,outer)
end

end
