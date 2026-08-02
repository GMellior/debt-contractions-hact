function Res = solve_steady_state(gridd,inc,par,num,bT,stil,mode,r_guess,fixed_r,fixed_w,verbose)
% Steady state in general equilibrium (GE) or at fixed prices (PE)

mode = upper(string(mode));
if mode~="GE" && mode~="PE"
    error('mode must be "GE" or "PE" ')
end
if mode=="PE" && (isempty(fixed_r) || isempty(fixed_w))
    error('PE requires fixed_r and fixed_w.')
end

% Gridpoints and income process generator
I       = gridd.I;
Nz      = gridd.Nz;
MMu     = gridd.MMu;
Aswitch = kron(inc.Aswitch0,speye(I));
D       = repmat(diff(gridd.b),1,Nz);

% Grid points below bT form the legacy region. Because bT can be an exact grid
% node (if exact_anchors = 1 in the main script), boundary_idx is the node at the operative debt limit
% If exact_anchors = 0, then boundary_idx is the gridpoint above i_buy -
% results are virtually identical with either approach

i_buy           = find(gridd.b<bT,1,'last');
if isempty(i_buy)
    i_buy = 0;
end
boundary_idx    = i_buy + 1;
active          = false(I,Nz);
if i_buy>0
    active(1:i_buy,:) = true;
end
desired         = zeros(I,Nz);
desired(active) = stil;

if isempty(r_guess)                    % Guess r
    rnow = 0.15*par.rho;
else
    rnow = r_guess;
end

Vguess     = [];
gap_prev   = NaN;
r_prev     = NaN;
market_gap = NaN;
Kd         = NaN;

% Market loop
for rloop=1:num.market_maxit

    if mode=="PE"
        rnow = fixed_r;
        wnow = fixed_w;
        Kd   = NaN;
    else
        if rnow+par.delta<=0
            error('The interest-rate guess implies r + delta <= 0')
        end
        Kd   = (par.alpha*par.Aprod/(rnow+par.delta))^(1/(1-par.alpha))*inc.avgZ;
        wnow = (1-par.alpha)*par.Aprod*(Kd/inc.avgZ)^par.alpha;
    end

    iiIncome  = repmat(wnow.*inc.z(:)',I,1);
    resources = iiIncome + rnow.*gridd.bb;

    if any(resources(:)<=0)
        error('Zero-drift consumption is non-positive at the supplied prices')
    end

    if isempty(Vguess)
        if par.sigma==1
            V = log(resources)./par.rho;
        else
            V = ((resources.^(1-par.sigma)-par.constant)./(1-par.sigma))./par.rho;
        end
    else
        V = Vguess;
    end

    hjb_error = Inf;
    % Get value function and policies
    for it=1:num.hjb_maxit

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
        Vbf                 = max(Vbf,1e-12);
        Vbb                 = max(Vbb,1e-12);
        cf                  = Vbf.^(-1/par.sigma);
        cb                  = Vbb.^(-1/par.sigma);
        sf                  = resources-cf;
        sb                  = resources-cb;
        % Upwind
        if par.sigma==1
            Hf = log(cf) + Vbf.*sf;
            Hb = log(cb) + Vbb.*sb;
            H0 = log(resources);
        else
            Hf = (cf.^(1-par.sigma)-par.constant)./(1-par.sigma) ...
                 + Vbf.*sf;
            Hb = (cb.^(1-par.sigma)-par.constant)./(1-par.sigma) ...
                 + Vbb.*sb;
            H0 = (resources.^(1-par.sigma)-par.constant)./(1-par.sigma);
        end

        % Hamiltonian comparison of forward, backward, and zero-drift choices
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

        % Build generator and update V
        X      = -Ib.*sb./repmat(gridd.dbgridb,1,Nz);
        Y      = -If.*sf./repmat(gridd.dbgridf,1,Nz) + Ib.*sb./repmat(gridd.dbgridb,1,Nz);
        Z      =  If.*sf./repmat(gridd.dbgridf,1,Nz);
        blocks = cell(Nz,1);
        for iz=1:Nz
            blocks{iz} = spdiags(Y(:,iz),0,I,I) + spdiags(X(2:I,iz),-1,I,I) + spdiags([0;Z(1:I-1,iz)],1,I,I);
        end
        A         = blkdiag(blocks{:}) + Aswitch;
        B         = (1/num.Delta+par.rho).*speye(MMu)-A;
        Vnew      = reshape(B\(u(:)+V(:)./num.Delta),I,Nz);
        hjb_error = max(abs(Vnew(:)-V(:)));
        if hjb_error<num.hjb_tol
            break
        end
        V         = Vnew;
    end

    if max(abs(sum(A,2)))>1e-7
        warning('Generator rows do not sum to zero; maximum error %.3e', ...
                max(abs(sum(A,2))))
    end

    [g,massnodes,kferes] = solve_stationary_kfe(A,gridd);
    Ksup                 = sum(gridd.bb.*g.*gridd.baydelta,'all');
    market_gap           = Ksup-Kd;
    Vguess               = V;

    if mode=="PE"
        break
    end

    if verbose
        fprintf('SS %s iter %d: r=% .7f, Ksup-Kdem=% .3e\n',char(mode),rloop,rnow,market_gap)
    end
    if abs(market_gap)<num.market_tol
        break
    end

    % Update interest rate
    if rloop==1 || ~isfinite(gap_prev) || abs(market_gap-gap_prev)<1e-12
        rnew = rnow-1e-4*market_gap;
    else
        rnew = rnow-market_gap*(rnow-r_prev)/(market_gap-gap_prev);
    end
    if ~isfinite(rnew) || rnew<=num.r_lower || rnew>=num.r_upper
        rnew = rnow-1e-4*sign(market_gap);
    end
    r_prev   = rnow;
    gap_prev = market_gap;
    rnow     = min(max(rnew,num.r_lower),num.r_upper);

end

Ksup                   = sum(gridd.bb.*g.*gridd.baydelta,'all');
AggC                   = sum(c.*g.*gridd.baydelta,'all');
AggY                   = par.Aprod*Ksup^par.alpha*inc.avgZ^(1-par.alpha);
Welfare                = sum(V.*g.*gridd.baydelta,'all');
Stats                  = inequality_stats(gridd,g,c);
Res.V                  = V;
Res.c                  = c;
Res.sav                = sav;
Res.dens               = g;
Res.mass_nodes         = massnodes;
Res.Cbig               = A;
Res.K                  = Ksup;
Res.K_demand           = Kd;
Res.r                  = rnow;
Res.wage               = wnow;
Res.Welfare            = Welfare;
Res.GDP                = AggY;
Res.AggC               = AggC;
Res.market_gap         = market_gap;
Res.SSconv             = mode=="PE" || abs(market_gap)<num.market_tol;
Res.convV              = hjb_error;
Res.kfe_residual       = kferes;
Res.inpvec             = [gridd.bmin;bT;par.alpha;0];
Res.ibuy               = i_buy;
Res.effective_boundary = gridd.b(boundary_idx);
Res.stil               = stil;
Res.drift_imposed      = imposed;
Res.crra               = par.sigma;
Res.rho                = par.rho;
Res.param              = struct('s',par.sigma,'alpha',par.alpha,'constant',par.constant,'rho',par.rho);
Res.gridd              = gridd;
Res.incproc            = inc;
Res.Aprod              = par.Aprod;
Res.d                  = par.delta;
Res.z_ave              = inc.avgZ;
Res.equilibrium_mode   = char(mode);
Res.stats              = Stats;
Res.Giniw              = Stats.gini_wealth;
Res.Ginic              = Stats.gini_consumption;
Res.debtors            = Stats.debtor_share;

if verbose
    fprintf('Completed %s SS: r=% .7f, K=% .6f, gap=% .3e\n', ...
            char(mode),Res.r,Res.K,Res.market_gap)
end

end
