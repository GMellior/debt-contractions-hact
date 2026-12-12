%% Online Appendix Section 4: other contraction sizes
% Called from run_appendix.m
%
% (1) For each contraction size chi, one-step tightenings announced at t = 0 and implemented at
%     a = 0,1,...,16 years (the path family of Section 1 with tau = 0). The best lead a*(chi) is the
%     vertex of a parabola through the best three dates, rounded to two decimals
% (2) Directional checks at the one-step tightening at a*(chi), as in Section 2: delay and advance
%     the whole contraction, delay the shallower part (grid points k..M) and advance the deeper part
%     (grid points 1..k). For each chi, the least negative delay is also computed as a
%     general-equilibrium finite difference (Table 4)
% (3) chi = 1.2, where delaying the shallower part raises welfare: projected-gradient search over all
%     M dates, as in Section 2, from the one-step tightening at a* and from a linear phase-in over 8
%     years
% (4) The end points of the search and the one-step tightening at a* on one common time grid

%% Settings for this section

s4.chi       = [0.3 0.5 0.7 0.8 0.9 1.0 1.1 1.2];       % Contraction sizes (as chi4 in run_appendix.m)
s4.leads     = 0:1:16;                                  % Implementation dates in the scan (years)
s4.tol       = 1e-8;                                    % GE tolerance in (2)-(4); the scan uses the paper's 1e-6
s4.eps0      = 0.25;                                    % Date change in the directional checks and gradients (years)
s4.hJ        = 1e-4;                                    % Finite-difference step of the Jacobian B
s4.chi_srch  = 1.2;                                     % Contraction size in the search
s4.lin_start = 8;                                       % Second starting path: linear phase-in over 8 years
s4.tmax      = 40;                                      % Latest switch-on date
s4.gtol      = 2e-4;                                    % Stop when max|projected gradient| < gtol (exact gradient)
s4.nRefresh  = 4;                                       % Rebuild B every nRefresh gradients
s4.max_move  = 3;                                       % Largest change of any date in one step (years)
s4.min_gain  = 1e-7;                                    % Smallest welfare gain for a step to be accepted
s4.maxrounds = 120;                                     % Rounds of the search

s4_dir = fullfile(output_dir,'section4');
if ~isfolder(s4_dir)
    mkdir(s4_dir);
end
nC    = numel(s4.chi);
bT4   = arrayfun(@(c) bT_grid(abs(chi_grid-c)<1e-9),s4.chi);   % terminal limits, exactly as in the wealth grid
bgrid = Res0.gridd.b(:);
RT    = cell(nC,1);                                             % terminal steady states
Mc    = zeros(nC,1);                                            % grid points in [b0,bT)
for c=1:nC
    L     = load(ss_name('GE',bT4(c),stil),'Res');
    RT{c} = L.Res;
    Mc(c) = find(bgrid<bT4(c)-1e-12,1,'last');
end
eps0  = s4.eps0;
Kfr   = @(r) inc.avgZ*((r+par.delta)/(par.alpha*par.Aprod)).^(1/(par.alpha-1));   % capital implied by r

num4                = num;                              % tighter GE tolerance for (2)-(4)
num4.transition_tol = s4.tol;

%% (1) Best lead for each contraction size

lead_file = fullfile(s4_dir,'S4_lead.mat');

if RESUME && isfile(lead_file)
    L  = load(lead_file,'LS');
    LS = L.LS;
else
    fprintf('\nSection 4: one-step tightenings at a = %g,...,%g years, %d contraction sizes\n',s4.leads(1),s4.leads(end),nC)
    nA = numel(s4.leads);
    J  = [kron((1:nC)',ones(nA,1)) repmat(s4.leads(:),nC,1)];   % [size, date]
    C  = nan(size(J,1),1);
    cv = nan(size(J,1),1);
    parfor (q=1:size(J,1),NW)
        [Time,bp] = make_path([J(q,2) 0 1],b0,bT4(J(q,1)),Tbase,bgrid,'mid');
        R         = solve_transition_path(Res0,RT{J(q,1)},Time,bp,num,"GE",false,[],[]);
        C(q)      = R.CEG;
        cv(q)     = R.conv;
    end
    CEG   = reshape(C,nA,nC);                               % date x size
    astar = nan(1,nC);
    for c=1:nC
        [~,k]    = max(CEG(:,c));
        k        = min(max(k,2),nA-1);
        p        = polyfit(s4.leads(k-1:k+1),CEG(k-1:k+1,c)',2);
        astar(c) = min(max(-p(2)/(2*p(1)),0),s4.leads(end));
    end
    LS.chi      = s4.chi;
    LS.bT       = bT4;
    LS.leads    = s4.leads;
    LS.CEG      = CEG;
    LS.conv_max = max(cv);
    LS.astar    = astar;
    LS.a        = round(astar*100)/100;                     % best lead used in (2)-(4)
    save(lead_file,'LS');
end

%% (2) Directional checks at the best lead

kkt_file = fullfile(s4_dir,'S4_kkt.mat');

if RESUME && isfile(kkt_file)
    L    = load(kkt_file,'KKT4');
    KKT4 = L.KKT4;
else
    fprintf('\nSection 4: directional checks at the best lead\n')
    Tgc = cell(nC,1);                                       % time grid for each size
    bpc = cell(nC,1);                                       % one-step tightening at a*
    for c=1:nC
        t      = LS.a(c)*ones(Mc(c),1);
        p      = [t; t+eps0; t-eps0];
        p      = p(p>=0 & p<=Tbase(end));
        Tg     = unique(sort([Tbase(:); p]));
        Tgc{c} = Tg([true; diff(Tg)>1e-9]);
        bpc{c} = path_from_dates(t,Tgc{c},bgrid,Mc(c),b0,bT4(c));
    end

    % General equilibrium at the one-step tightening
    RB = cell(nC,1);
    parfor (c=1:nC,NW)
        R     = solve_transition_path(Res0,RT{c},Tgc{c},bpc{c},num4,"GE",false,[],[]);
        RB{c} = struct('CEG',R.CEG,'conv',R.conv,'r_t',R.r_t,'K_t',R.K_t,'Xi_t',R.Xi_t,'W1',R.W1,'W0',R.W0);
    end

    % Transitions at fixed prices: base, columns of the Jacobian, whole contraction later and
    % earlier, delaying grid points k..M, advancing grid points 1..k
    jobs = {};
    for c=1:nC
        M           = Mc(c);
        Tg          = Tgc{c};
        N           = numel(Tg)-1;
        x0          = Kfr(RB{c}.r_t(2:N));
        t           = LS.a(c)*ones(M,1);
        jobs{end+1} = struct('c',c,'tag','base','bp',bpc{c},'x',x0);                                    %#ok<SAGROW>
        for j=1:N-1
            xj          = x0;
            xj(j)       = xj(j)+s4.hJ;
            jobs{end+1} = struct('c',c,'tag',sprintf('col%d',j),'bp',bpc{c},'x',xj);                     %#ok<SAGROW>
        end
        jobs{end+1} = struct('c',c,'tag','c+','bp',path_from_dates(t+eps0,Tg,bgrid,M,b0,bT4(c)),'x',x0); %#ok<SAGROW>
        jobs{end+1} = struct('c',c,'tag','c-','bp',path_from_dates(t-eps0,Tg,bgrid,M,b0,bT4(c)),'x',x0); %#ok<SAGROW>
        for k=2:M
            tk          = t;
            tk(k:M)     = tk(k:M)+eps0;
            jobs{end+1} = struct('c',c,'tag',sprintf('d%d',k),'bp',path_from_dates(tk,Tg,bgrid,M,b0,bT4(c)),'x',x0); %#ok<SAGROW>
        end
        for k=1:M-1
            tk          = t;
            tk(1:k)     = tk(1:k)-eps0;
            jobs{end+1} = struct('c',c,'tag',sprintf('a%d',k),'bp',path_from_dates(tk,Tg,bgrid,M,b0,bT4(c)),'x',x0); %#ok<SAGROW>
        end
    end
    nj  = numel(jobs);
    out = cell(nj,1);
    fprintf('  %d transitions at fixed prices\n',nj)
    parfor (q=1:nj,NW)
        Jq          = jobs{q};
        Kg          = [Res0.K; Jq.x(:)];
        numF        = num4;
        numF.r_path = par.alpha*par.Aprod*(Kg/inc.avgZ).^(par.alpha-1)-par.delta;
        numF.w_path = (1-par.alpha)*par.Aprod*(Kg/inc.avgZ).^par.alpha;
        R           = solve_transition_path(Res0,RT{Jq.c},Tgc{Jq.c},Jq.bp(:),numF,"FIX",false,[],[]);
        out{q}      = struct('CEG',R.CEG,'Ks',R.K_t(2:end-1));
    end

    % Welfare change per year in each direction: direct (fixed prices) plus price term
    jc   = cellfun(@(Jq) Jq.c,jobs);
    tags = cellfun(@(Jq) Jq.tag,jobs,'UniformOutput',false);
    KKT4 = struct('chi',num2cell(s4.chi(:)),'bT',num2cell(bT4(:)),'a',num2cell(LS.a(:)));
    for c=1:nC
        M      = Mc(c);
        Tg     = Tgc{c};
        N      = numel(Tg)-1;
        nx     = N-1;
        dt     = diff(Tg);
        q      = find(jc==c);
        lab    = tags(q);
        pick   = @(name) out{q(strcmp(lab,name))};
        ob     = pick('base');
        Kb     = ob.Ks;
        Cb     = ob.CEG;
        Kc     = zeros(nx,nx);
        for j=1:nx
            oj      = pick(sprintf('col%d',j));
            Kc(:,j) = oj.Ks;
        end
        B      = (Kc-Kb)/s4.hJ;
        disc   = [1; cumprod(1./(1+par.rho*dt(1:end-1)))];
        wgt    = disc.*dt./(1+par.rho*dt);
        xi     = wgt(2:N).*RB{c}.Xi_t(2:N);
        lambda = (eye(nx)-B)'\xi;
        dCEGdW = 100/(1-par.sigma)*(RB{c}.W1/RB{c}.W0)^(1/(1-par.sigma))/RB{c}.W1;
        Gh     = @(o) (o.CEG-Cb) + dCEGdW*(lambda'*(o.Ks-Kb));
        gd     = zeros(M,1);                                % delay grid points k..M
        ga     = zeros(M,1);                                % advance grid points 1..k
        for k=2:M
            gd(k) = Gh(pick(sprintf('d%d',k)))/eps0;
        end
        for k=1:M-1
            ga(k) = Gh(pick(sprintf('a%d',k)))/eps0;
        end
        [~,kd]       = max(gd(2:M));
        KKT4(c).M    = M;
        KKT4(c).W    = RB{c}.CEG;
        KKT4(c).conv = RB{c}.conv;
        KKT4(c).gc   = (Gh(pick('c+'))-Gh(pick('c-')))/(2*eps0);     % whole contraction, central difference
        KKT4(c).gcp  = Gh(pick('c+'))/eps0;                          % delay the whole contraction
        KKT4(c).gcm  = Gh(pick('c-'))/eps0;                          % advance the whole contraction
        KKT4(c).gd   = gd;
        KKT4(c).ga   = ga;
        KKT4(c).maxd = max(gd(2:M));
        KKT4(c).maxa = max(ga(1:M-1));
        KKT4(c).kchk = kd+1;                                         % least negative delay
    end

    % Least negative delay by a general-equilibrium finite difference, for each size
    kchk = [KKT4.kchk];
    a4   = LS.a;
    Wfd  = zeros(nC,1);
    parfor (c=1:nC,NW)
        M             = Mc(c);
        tk            = a4(c)*ones(M,1);
        tk(kchk(c):M) = tk(kchk(c):M)+eps0;
        R             = solve_transition_path(Res0,RT{c},Tgc{c},path_from_dates(tk,Tgc{c},bgrid,M,b0,bT4(c)),num4,"GE",false,[],RB{c}.K_t);
        Wfd(c)        = (R.CEG-RB{c}.CEG)/eps0;
    end
    for c=1:nC
        KKT4(c).Wfd = Wfd(c);
    end
    save(kkt_file,'KKT4');
end

%% (3) Search over all monotone paths for chi = 1.2

cs         = find(abs(s4.chi-s4.chi_srch)<1e-9);
bT         = bT4(cs);
ResT       = RT{cs};
M          = Mc(cs);
aS         = LS.a(cs);                                  % best lead for this size
u          = (bgrid(1:M)-b0)/(bT-b0);
state_file = fullfile(s4_dir,'S4_search.mat');
T0         = {aS*ones(M,1),sprintf('one-step at %.2f',aS); s4.lin_start*u,sprintf('linear over %g years',s4.lin_start)};
nS         = size(T0,1);

% Resume a finished or interrupted run
r_start  = 1;
finished = false;
if RESUME && isfile(state_file)
    L        = load(state_file,'st','iround','finished');
    st       = L.st;
    r_start  = L.iround+1;
    finished = L.finished;
else
    st = struct('t',T0(:,1),'name',T0(:,2),'W',NaN,'base',[],'phase','B','alpha',[],'trial',[], ...
                'rej',0,'done',false,'hist',[],'hx',[],'ngrad',0,'g',[],'lambda',[], ...
                'corr',[],'force',false,'exact',false);
end

if ~finished
    fprintf('\nSection 4: search over monotone paths, chi = %.1f (%d dates)\n',s4.chi_srch,M)

    for iround=r_start:s4.maxrounds

        % (i) Transitions to solve in this round
        % 'B' (initial path, cold start) and 'S' (trial step): one GE transition
        % 'G' (gradient): frozen-price (FIX) transitions at the current path
        jobs = {};
        for s=1:nS
            if st(s).done
                continue
            end
            switch st(s).phase
                case {'B','S'}
                    if st(s).phase=='B'
                        tt = st(s).t;
                    else
                        tt = st(s).trial;
                    end
                    p  = [tt(:); tt(:)+eps0; tt(:)-eps0];
                    p  = p(p>=0 & p<=Tbase(end));
                    Tg = unique(sort([Tbase(:); p]));
                    Tg = Tg([true; diff(Tg)>1e-9]);
                    x  = [];
                    if st(s).phase=='S'
                        x = interp1(st(s).base.Time,st(s).base.K_t,Tg,'linear','extrap');
                    end
                    jobs{end+1} = struct('s',s,'kind','GE','tag','ge','Tg',Tg,'bp',path_from_dates(tt,Tg,bgrid,M,b0,bT),'x',x); %#ok<SAGROW>
                case 'G'
                    t           = st(s).t;
                    Tg          = st(s).base.Time;
                    N           = numel(Tg)-1;
                    st(s).exact = isempty(st(s).corr) || st(s).force || mod(st(s).ngrad,s4.nRefresh)==0;
                    x0          = Kfr(st(s).base.r_t(2:N));
                    bp0         = path_from_dates(t,Tg,bgrid,M,b0,bT);
                    jobs{end+1} = struct('s',s,'kind','FIX','tag','base','Tg',Tg,'bp',bp0,'x',x0);                %#ok<SAGROW>
                    if st(s).exact
                        for j=1:N-1
                            xj          = x0;
                            xj(j)       = xj(j)+s4.hJ;
                            jobs{end+1} = struct('s',s,'kind','FIX','tag',sprintf('col%d',j),'Tg',Tg,'bp',bp0,'x',xj); %#ok<SAGROW>
                        end
                    end
                    jobs{end+1} = struct('s',s,'kind','FIX','tag','c+','Tg',Tg,'bp',path_from_dates(t+eps0,Tg,bgrid,M,b0,bT),'x',x0); %#ok<SAGROW>
                    if t(1)>=eps0
                        jobs{end+1} = struct('s',s,'kind','FIX','tag','c-','Tg',Tg,'bp',path_from_dates(t-eps0,Tg,bgrid,M,b0,bT),'x',x0); %#ok<SAGROW>
                    end
                    for k=2:M
                        tk          = t;
                        tk(k:M)     = tk(k:M)+eps0;
                        jobs{end+1} = struct('s',s,'kind','FIX','tag',sprintf('d%d',k),'Tg',Tg,'bp',path_from_dates(tk,Tg,bgrid,M,b0,bT),'x',x0); %#ok<SAGROW>
                    end
            end
        end
        if isempty(jobs)
            break
        end

        % (ii) Solve
        nj  = numel(jobs);
        out = cell(nj,1);
        parfor (q=1:nj,NW)
            Jq = jobs{q};
            if strcmp(Jq.kind,'GE')
                R      = solve_transition_path(Res0,ResT,Jq.Tg,Jq.bp,num4,"GE",false,[],Jq.x);
                out{q} = struct('CEG',R.CEG,'conv',R.conv,'outer',R.outer,'Time',Jq.Tg,'K_t',R.K_t, ...
                                'r_t',R.r_t,'Xi_t',R.Xi_t,'W1',R.W1,'W0',R.W0);
            else
                Kg          = [Res0.K; Jq.x(:)];
                numF        = num4;
                numF.r_path = par.alpha*par.Aprod*(Kg/inc.avgZ).^(par.alpha-1)-par.delta;
                numF.w_path = (1-par.alpha)*par.Aprod*(Kg/inc.avgZ).^par.alpha;
                R           = solve_transition_path(Res0,ResT,Jq.Tg,Jq.bp(:),numF,"FIX",false,[],[]);
                out{q}      = struct('CEG',R.CEG,'Ks',R.K_t(2:end-1));
            end
        end

        % (iii) Update each start
        js   = cellfun(@(Jq) Jq.s,jobs);
        tags = cellfun(@(Jq) Jq.tag,jobs,'UniformOutput',false);
        for s=1:nS
            if st(s).done
                continue
            end
            q         = find(js==s);
            new_trial = false;
            switch st(s).phase

                case 'B'
                    o           = out{q};
                    st(s).base  = o;
                    st(s).W     = o.CEG;
                    st(s).phase = 'G';
                    fprintf('round %3d  start %d (%s): W=%.5f\n',iround,s,st(s).name,o.CEG)

                case 'S'
                    % Accept the trial step if GE welfare rises
                    o = out{q};
                    if o.CEG>st(s).W+s4.min_gain && o.conv<=1e-6
                        st(s).t     = st(s).trial;
                        st(s).W     = o.CEG;
                        st(s).base  = o;
                        st(s).alpha = 1.5*st(s).alpha;
                        st(s).phase = 'G';
                    else
                        st(s).alpha = st(s).alpha/2;
                        st(s).rej   = st(s).rej+1;
                        if st(s).rej>=3 && ~st(s).exact
                            st(s).force = true;                  % check the direction with a new Jacobian
                            st(s).phase = 'G';
                        elseif st(s).rej>6
                            st(s).done  = true;
                            fprintf('round %3d  start %d stalled (step too small); W=%.5f\n',iround,s,st(s).W)
                        else
                            new_trial   = true;
                        end
                    end

                case 'G'
                    % Gradient at the current path: g(1) shifts all dates, g(k) delays dates k..M
                    t      = st(s).t;
                    base   = st(s).base;
                    Tg     = base.Time;
                    N      = numel(Tg)-1;
                    nx     = N-1;
                    dt     = diff(Tg);
                    tmx    = 0.5*(Tg(2:N)+Tg(3:N+1));                   % midpoints of intervals 2..N
                    lab    = tags(q);
                    pick   = @(name) out{q(strcmp(lab,name))};
                    ob     = pick('base');
                    Kb     = ob.Ks;
                    Cb     = ob.CEG;
                    disc   = [1; cumprod(1./(1+par.rho*dt(1:end-1)))];
                    wgt    = disc.*dt./(1+par.rho*dt);
                    xi     = wgt(2:N).*base.Xi_t(2:N);
                    lamA   = [];
                    if ~isempty(st(s).corr)
                        lamA = xi + interp1(st(s).corr.tm,st(s).corr.dens,tmx,'linear','extrap').*dt(2:N);
                    end
                    if st(s).exact
                        Kc = zeros(nx,nx);
                        for j=1:nx
                            oj      = pick(sprintf('col%d',j));
                            Kc(:,j) = oj.Ks;
                        end
                        B          = (Kc-Kb)/s4.hJ;
                        lambda     = (eye(nx)-B)'\xi;
                        st(s).corr = struct('tm',tmx,'dens',(lambda-xi)./dt(2:N));
                    else
                        lambda     = lamA;
                    end
                    dCEGdW = 100/(1-par.sigma)*(base.W1/base.W0)^(1/(1-par.sigma))/base.W1;
                    oc     = pick('c+');
                    ocm    = [];
                    if t(1)>=eps0
                        ocm = pick('c-');
                    end

                    % Gradient for lambda, and (at an exact gradient) for the reused lambda, to measure its error
                    Gh   = @(o,lam) (o.CEG - Cb) + dCEGdW*(lam'*(o.Ks - Kb));
                    lams = {lambda};
                    if st(s).exact && ~isempty(lamA)
                        lams{2} = lamA;
                    end
                    G = zeros(M,numel(lams));
                    for il=1:numel(lams)
                        if ~isempty(ocm)
                            G(1,il) = (Gh(oc,lams{il}) - Gh(ocm,lams{il}))/(2*eps0);
                        else
                            G(1,il) = Gh(oc,lams{il})/eps0;
                        end
                        for k=2:M
                            G(k,il) = Gh(pick(sprintf('d%d',k)),lams{il})/eps0;
                        end
                    end
                    g    = G(:,1);
                    x    = [t(1); diff(t)];
                    proj = @(gg) gg.*~((x<=1e-12 & gg<0) | (t>=s4.tmax & gg>0));
                    pg   = proj(g);
                    errA = NaN;
                    if size(G,2)==2
                        errA = max(abs(proj(G(:,2))-pg));
                    end

                    st(s).g             = g;
                    st(s).lambda        = lambda;
                    st(s).ngrad         = st(s).ngrad+1;
                    st(s).hist(end+1,:) = [iround st(s).W t' max(abs(pg)) base.conv];
                    st(s).hx(end+1,:)   = [iround st(s).exact max(abs(pg)) errA];
                    fprintf('round %3d  start %d (%s): W=%.5f  max|pg|=%.2e  exact=%d  distinct dates=%d  t in [%.3f, %.3f]\n', ...
                            iround,s,st(s).name,st(s).W,max(abs(pg)),st(s).exact,numel(uniquetol(t,1e-3,'DataScale',1)),min(t),max(t))
                    if st(s).exact
                        st(s).force = false;
                        if max(abs(pg))<s4.gtol
                            st(s).done = true;
                            continue
                        end
                    elseif max(abs(pg))<4*s4.gtol
                        st(s).force = true;                      % confirm with a new Jacobian at the same point
                        continue
                    end
                    if isempty(st(s).alpha)
                        st(s).alpha = 1/max(abs(pg));
                    end
                    new_trial   = true;
                    st(s).phase = 'S';
                    st(s).rej   = 0;
            end

            % Projected step: x <- max(0, x + alpha*g), with no date moving by more than max_move
            if new_trial
                t  = st(s).t;
                x  = [t(1); diff(t)];
                al = st(s).alpha;
                for it=1:40
                    xn = max(0,x+al*st(s).g);
                    tn = min(cumsum(xn),s4.tmax);
                    d  = max(abs(tn-t));
                    if d<=s4.max_move
                        break
                    end
                    al = al*0.95*s4.max_move/d;
                end
                st(s).trial = tn;
            end
        end
        finished = false;
        save(state_file,'st','iround','finished');
    end
    finished = true;
    save(state_file,'st','iround','finished');
end

%% (4) End points and the one-step tightening at a* on one common time grid

common_file = fullfile(s4_dir,'S4_common_grid.mat');

if RESUME && isfile(common_file)
    L   = load(common_file,'CG4');
    CG4 = L.CG4;
else
    fprintf('\nSection 4: common time grid\n')
    P    = [{st.t}, {aS*ones(M,1)}];
    allt = unique(round(cell2mat(P(:)),6));
    Tg   = unique(sort([Tbase(:); allt]));
    Tg   = Tg([true; diff(Tg)>1e-9]);
    nP   = numel(P);
    W    = zeros(nP,1);
    cv   = zeros(nP,1);
    parfor (q=1:nP,NW)
        R     = solve_transition_path(Res0,ResT,Tg,path_from_dates(P{q},Tg,bgrid,M,b0,bT),num4,"GE",false,[],[]);
        W(q)  = R.CEG;
        cv(q) = R.conv;
    end
    CG4.N        = numel(Tg);
    CG4.W_end    = W(1:nS);
    CG4.W_oneoff = W(end);
    CG4.conv_max = max(cv);
    save(common_file,'CG4');
end

%% Results

fid = fopen(fullfile(s4_dir,'section4_results.txt'),'w');
for fo = [1 fid]
    fprintf(fo,'\nBest one-step tightening for each size (scan over a = %g,...,%g years; largest conv %.1e)\n',s4.leads(1),s4.leads(end),LS.conv_max);
    fprintf(fo,'  CEG by implementation date:\n');
    for c=1:nC
        fprintf(fo,'    chi = %.1f: %s\n',s4.chi(c),mat2str(LS.CEG(:,c)',4));
    end

    fprintf(fo,'\nTable 4: best one-step tightening in each scan and directional checks (pp per year, dates moved by %.2f years)\n',s4.eps0);
    rows = {'chi','%9.1f',[KKT4.chi]; ...
            'Best lead (years)','%9.2f',[KKT4.a]; ...
            'CEG, one-step at best lead','%9.3f',[KKT4.W]; ...
            'CEG, immediate','%9.3f',LS.CEG(1,:); ...
            'Delay whole contraction','%9.4f',[KKT4.gcp]; ...
            'Advance whole contraction','%9.4f',[KKT4.gcm]; ...
            'Largest, delay upper part','%9.5f',[KKT4.maxd]; ...
            'Largest, advance lower part','%9.4f',[KKT4.maxa]; ...
            'Delay checked in GE: adjoint','%9.5f',arrayfun(@(r) r.gd(r.kchk),KKT4)'; ...
            '                     GE','%9.5f',[KKT4.Wfd]; ...
            '  at grid point k','%9d',[KKT4.kchk]; ...
            'Whole contraction (central)','%9.5f',[KKT4.gc]};
    for i=1:size(rows,1)
        fprintf(fo,'  %-29s',rows{i,1});
        fprintf(fo,rows{i,2},rows{i,3});
        fprintf(fo,'\n');
    end

    fprintf(fo,'\nSearch over %d ordered dates, chi = %.1f (CEG on a common grid of %d points, largest conv %.1e)\n',M,s4.chi_srch,CG4.N,CG4.conv_max);
    for s=1:nS
        hx      = st(s).hx;
        conv_ok = st(s).done && hx(end,2)==1 && hx(end,3)<s4.gtol;
        fprintf(fo,'  start %d (%s): %d gradients (%d exact), met gtol: %d (max|pg| %.1e); CEG own grid %.5f, common grid %.5f\n', ...
                s,st(s).name,st(s).ngrad,sum(hx(:,2)),conv_ok,hx(end,3),st(s).W,CG4.W_end(s));
        [uv,~,ic] = uniquetol(st(s).t,1e-3,'DataScale',1);
        for j=1:numel(uv)
            k = find(ic==j);
            fprintf(fo,'     t = %.3f  grid points %d-%d  b in [%.3f, %.3f]\n',uv(j),min(k),max(k),bgrid(min(k)),bgrid(max(k)));
        end
    end
    fprintf(fo,'  one-step tightening at %.2f: common grid %.5f\n',aS,CG4.W_oneoff);
end
fclose(fid);
