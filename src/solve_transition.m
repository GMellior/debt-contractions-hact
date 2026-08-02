function R = solve_transition(Res0,ResT,Time,eval_times,num,mode,store_distribution,verbose)
% Transition - general equilibrium (GE) or partial equilibrium (PE)

mode = upper(string(mode));
if mode~="GE" && mode~="PE"
    error('mode must be "GE" or "PE".')
end
if ~strcmpi(ResT.equilibrium_mode,mode)
    error('The terminal steady state and transition use different modes.')
end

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
b0           = Res0.inpvec(1);
bT           = ResT.inpvec(2);
stil         = ResT.stil;
i_buy        = find(gridd.b<bT,1,'last');
if isempty(i_buy)
	i_buy=0;
end
boundary_idx = i_buy+1;
active       = false(I,Nz);
if i_buy>0
    active(1:i_buy,:) = true;
end
desired         = zeros(I,Nz);
desired(active) = stil;
legacy          = repmat(gridd.b<bT,1,Nz);
Kguess          = linspace(Res0.K,ResT.K,N+1)';
if mode=="PE"
    Kguess(:) = Res0.K;
    max_outer = 1;
else
    max_outer = num.transition_maxit;
end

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
        else
            Kn     = max(Kguess(n),1e-12);
            r_t(n) = par.alpha*par.Aprod*(Kn/inc.avgZ)^(par.alpha-1)-par.delta;
            w_t(n) = (1-par.alpha)*par.Aprod*(Kn/inc.avgZ)^par.alpha;
        end

        iiIncome  = repmat(w_t(n).*inc.z(:)',I,1);
        resources = iiIncome + r_t(n).*gridd.bb;
        if any(resources(:)<=0)
            error('Zero-drift consumption is non-positive during the transition')
        end
        Vnext      = V_t(:,:,n+1);
        V          = Vnext;
        % step_error = Inf;

        % Value function
        for it=1:1 

            % Forward and backward derivatives
            Vbf          = zeros(I,Nz);
            Vbb          = zeros(I,Nz);
            Vbf(1:I-1,:) = (V(2:I,:)-V(1:I-1,:))./D;
            Vbf(I,:)     = resources(I,:).^(-par.sigma);
            Vbb(2:I,:)   = (V(2:I,:)-V(1:I-1,:))./D;

            % State constraints in the legacy region and at bT
            max_feasible = max(resources-num.c_min,0);
            imposed      = min(desired,max_feasible);

            if i_buy>0
                c_constraint   = max(resources(1:i_buy,:)-imposed(1:i_buy,:),1e-12);
                Vbb(1:i_buy,:) = c_constraint.^(-par.sigma);
                Vbf(1:i_buy,:) = max(Vbf(1:i_buy,:),Vbb(1:i_buy,:));
            end
            Vbb(boundary_idx,:) = resources(boundary_idx,:).^(-par.sigma);

            % Candidate consumption and savings policies
            Vbf = max(Vbf,1e-12);
            Vbb = max(Vbb,1e-12);
            cf  = Vbf.^(-1/par.sigma);
            cb  = Vbb.^(-1/par.sigma);
            sf  = resources-cf;
            sb  = resources-cb;

            if par.sigma==1
                Hf = log(cf) + Vbf.*sf;
                Hb = log(cb) + Vbb.*sb;
                H0 = log(resources);
            else
                Hf = (cf.^(1-par.sigma)-par.constant)./(1-par.sigma) + Vbf.*sf;
                Hb = (cb.^(1-par.sigma)-par.constant)./(1-par.sigma) + Vbb.*sb;
                H0 = (resources.^(1-par.sigma)-par.constant)./(1-par.sigma);
            end

            % Hamiltonian comparison
            Iunique = (sb<0).*(~(sf>0)) + (~(sb<0)).*(sf>0);
            Iboth   = (sb<0).*(sf>0);
            Ib      = Iunique.*(sb<0).*(Hb>H0) + Iboth.*(Hb>Hf).*(Hb>H0);
            If      = Iunique.*(sf>0).*(Hf>H0) + Iboth.*(Hf>Hb).*(Hf>H0);
            I0      = 1-Ib-If;

            c       = cf.*If + cb.*Ib + resources.*I0;
            sav     = sb.*Ib + sf.*If;

            if par.sigma==1
                u = log(c);
            else
                u = (c.^(1-par.sigma)-par.constant)./(1-par.sigma);
            end

            % Infinitesimal generator
            X = -Ib.*sb./repmat(gridd.dbgridb,1,Nz);
            Y = -If.*sf./repmat(gridd.dbgridf,1,Nz) + Ib.*sb./repmat(gridd.dbgridb,1,Nz);
            Z =  If.*sf./repmat(gridd.dbgridf,1,Nz);

            blocks = cell(Nz,1);
            for iz=1:Nz
                blocks{iz} = spdiags(Y(:,iz),0,I,I) + spdiags(X(2:I,iz),-1,I,I) + spdiags([0;Z(1:I-1,iz)],1,I,I);
            end
            A          = blkdiag(blocks{:}) + Aswitch;
            B          = (1/dt(n) + par.rho).*speye(MMu)-A;
            Vnew       = reshape(B\(u(:) + Vnext(:)./dt(n)),I,Nz);
            % step_error = max(abs(Vnew(:)-V(:)));
            V          = Vnew;
        end

        V_t(:,:,n)   = V;
        c_t(:,:,n)   = c;
        A_t{n}       = A;
    end

    %% KFE
    massnodes       = zeros(MMu,N+1);
    mass0           = Res0.dens.*gridd.baydelta;
    massnodes(:,1)  = mass0(:)./sum(mass0,'all');
    K_t             = zeros(N+1,1);
    K_t(1)          = sum(massnodes(:,1).*gridd.bb(:));

    for n=1:N
        massnodes(:,n+1) = (speye(MMu)-dt(n).*A_t{n}')\massnodes(:,n);
        massnodes(:,n+1) = max(massnodes(:,n+1),0);
        massnodes(:,n+1) = massnodes(:,n+1)./sum(massnodes(:,n+1));
        K_t(n+1)         = sum(massnodes(:,n+1).*gridd.bb(:));
    end

    if mode=="PE"
        conv = 0;
        break
    end

    if N>1
        conv = max(abs(Kguess(2:N)-K_t(2:N)));
    else
        conv = abs(Kguess(1)-K_t(1));
    end

    if verbose && (outer==1 || mod(outer,20)==0)
        fprintf('Transition %s iter %d: capital-path error %.3e\n', ...
                char(mode),outer,conv)
    end
    if conv<num.transition_tol
        break
    end

    Kguess(2:N) = num.relax.*Kguess(2:N) + (1-num.relax).*K_t(2:N);
    Kguess(1)   = Res0.K;
    Kguess(end) = ResT.K;
end

% Store extra results
legacy_mass_t = zeros(N+1,1);
welfare_t     = zeros(N+1,1);
debtors_t     = zeros(N+1,1);
Giniw_t       = zeros(N+1,1);
Ginic_t       = zeros(N+1,1);

if store_distribution
    g_t = zeros(I,Nz,N+1);
end

for n=1:N+1
    gn = reshape(massnodes(:,n),I,Nz)./gridd.baydelta;

    if store_distribution
        g_t(:,:,n) = gn;
    end

    legacy_mass_t(n) = sum(massnodes(legacy(:),n));
    Vn               = V_t(:,:,n);
    welfare_t(n)     = sum(massnodes(:,n).*Vn(:));
    c_for_stats      = c_t(:,:,min(n,N));
    Stats            = inequality_stats(gridd,gn,c_for_stats);
    debtors_t(n)     = Stats.debtor_share;
    Giniw_t(n)       = Stats.gini_wealth;
    Ginic_t(n)       = Stats.gini_consumption;
end

W_before = sum(massnodes(:,1).*Res0.V(:));
Vimpact  = V_t(:,:,1);
W_after  = sum(massnodes(:,1).*Vimpact(:));

if par.sigma==1
    CEG   = 100*(exp(par.rho*(W_after-W_before))-1);
else
    shift = par.constant/(par.rho*(1-par.sigma));
    ratio = (W_after+shift)/(W_before+shift);
    if ratio<=0
        CEG = NaN;
    else
        CEG = 100*(ratio^(1/(1-par.sigma))-1);
    end
end

if par.sigma==1
    StateCEG = 100*(exp(par.rho*(Vimpact-Res0.V))-1);
else
    shift           = par.constant/(par.rho*(1-par.sigma));
    ratio           = (Vimpact+shift)./(Res0.V+shift);
    StateCEG        = nan(size(ratio));
    valid           = ratio>0;
    StateCEG(valid) = 100*(ratio(valid).^(1/(1-par.sigma))-1);
end

M0           = legacy_mass_t(1);
massratio_t  = legacy_mass_t./max(M0,eps);
compliance_t = 1-massratio_t;
eval_index   = zeros(numel(eval_times),1);
for k=1:numel(eval_times)
    [~,eval_index(k)] = min(abs(Time-eval_times(k)));
end

R.equilibrium_mode    = char(mode);
R.Time                = Time;
R.dt                  = dt;
R.r_t                 = r_t;
R.w_t                 = w_t;
R.K_guess             = Kguess;
R.K_t                 = K_t;
R.AgWt                = welfare_t;
R.CEG                 = CEG;
R.StateCEG            = StateCEG;
R.W_before            = W_before;
R.W_after             = W_after;
R.massbelow_t         = legacy_mass_t;
R.massbelow_initial   = M0;
R.massratio_t         = massratio_t;
R.compliance_t        = compliance_t;
R.eval_times          = eval_times(:);
R.eval_index          = eval_index;
R.massratio_at_eval   = massratio_t(eval_index);
R.compliance_at_eval  = compliance_t(eval_index);
R.massratio_terminal  = massratio_t(end);
R.compliance_terminal = compliance_t(end);
R.debtors_t           = debtors_t;
R.Giniw_t             = Giniw_t;
R.Ginic_t             = Ginic_t;
R.b0                  = b0;
R.b1                  = bT;
R.stil                = stil;
R.conv                = conv;
R.outer_iterations    = outer;
R.terminal_K_gap      = K_t(end)-ResT.K;
R.gridd               = gridd;

if store_distribution
    R.g_t = g_t;
end

if verbose
    fprintf('Completed %s transition: CEG=% .5f%%, conv=%.3e\n', ...
            char(mode),CEG,conv)
end

end
