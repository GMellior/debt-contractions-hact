%% Online Appendix Section 2: search over monotone implementation paths (chi = 0.5)
% Called from run_appendix.m, after Section 1 (it starts from the best path found there)
%
% On the wealth grid, a monotone path of the operative limit is a set of ordered switch-on dates
% t(1) <= ... <= t(M), one for each of the M grid points in [b0,bT) (path_from_dates.m)
%
% (1) Directional checks at the best one-step tightening, a*: shift the whole contraction, and
%     delay the shallower part of it (grid points k..M) by eps, for k = 2..M. All transitions
%     share one time grid
% (2) Check of the gradient approximation at a* against the directional checks in (1)
% (3) Projected-gradient search over all M dates, from 4 starting paths. The gradient
%     combines a direct welfare change at fixed prices with a price term (Online Appendix
%     Section 6): lambda = (I-B)'\xi, where B is the capital-supply Jacobian (finite differences)
%     and xi the discounted price weight Xi_t. B is rebuilt at the first gradient, every
%     nRefresh-th gradient, after 3 rejected steps, and before convergence is declared; in
%     between, lambda reuses the last GE correction (lambda - xi). A step is accepted only if
%     general-equilibrium welfare rises
% (4) The end points and one-step tightenings on one common time grid (Table 2)
% (5) Figure

%% Settings

s2.bT        = -0.5;                                  % chi = 0.5
s2.tol       = 1e-8;                                  % GE tolerance on the capital path
s2.eps0      = 0.25;                                  % Date change in the directional checks and gradients (years)
s2.eps_check = 0.5;                                   % Second date change, to check linearity in (1)
s2.hJ        = 1e-4;                                  % Finite-difference step of the Jacobian B
s2.tmax      = 40;                                    % Latest switch-on date
s2.gtol      = 2e-4;                                  % Stop when max|projected gradient| < gtol (exact gradient)
s2.nRefresh  = 4;                                     % Rebuild B every nRefresh gradients
s2.max_move  = 3;                                     % Largest change of any date in one step (years)
s2.min_gain  = 1e-7;                                  % Smallest welfare gain for a step to be accepted
s2.maxrounds = 270;                                   % Rounds of the search
s2.common_a  = (7.90:0.05:8.60)';                     % One-step tightenings on the common grid

s2_dir       = fullfile(output_dir,'section2');
if ~isfolder(s2_dir)
    mkdir(s2_dir);
end
s1_search    = fullfile(output_dir,'section1',sprintf('S1_search_bT_%.2f.mat',s2.bT));
if ~isfile(s1_search)
    error('Section 2 starts from the best path of Section 1: run Section 1 first.')
end
L            = load(s1_search,'O');
O1           = L.O;                                   % best path in the family (Section 1)
L            = load(ss_name('GE',s2.bT,stil),'Res');
ResT         = L.Res;
bgrid        = Res0.gridd.b(:);
bT           = s2.bT;
M            = find(bgrid<bT-1e-12,1,'last');         % grid points in [b0,bT)
eps0         = s2.eps0;
Kfr          = @(r) inc.avgZ*((r+par.delta)/(par.alpha*par.Aprod)).^(1/(par.alpha-1));   % capital implied by r

num2                = num;                            % tighter GE tolerance for this section
num2.transition_tol = s2.tol;

%% (1) Directional checks at the best one-step tightening

% Best date: parabola through the one-step tightenings of the Section 1 search nearest its best
H       = O1.H;
j0      = H(:,2)==0;
aa      = H(j0,1);
ff      = H(j0,4);
[aa,iu] = unique(aa);
ff      = ff(iu);
[~,ib]  = max(ff);
sel     = max(1,ib-1):min(numel(aa),ib+1);
if numel(sel)==3
    c     = polyfit(aa(sel),ff(sel),2);
    astar = -c(2)/(2*c(1));
else
    astar = aa(ib);
end
astar = round(astar*1000)/1000;

kkt_file = fullfile(s2_dir,'S2_kkt.mat');

if RESUME && isfile(kkt_file)
    L   = load(kkt_file,'KKT');
    KKT = L.KKT;
else
    fprintf('\nSection 2: directional checks at a* = %.3f\n',astar)
    Tc    = unique(sort([Tbase; astar-eps0; astar; astar+eps0; astar+s2.eps_check]));
    tm    = 0.5*(Tc(1:end-1)+Tc(2:end));
    Kinit = interp1(O1.Time,O1.K_t,Tc,'linear','extrap');
    jump  = @(a) b0 + (bT-b0)*(tm>a);

    % Jobs: label, k, date change, path of the limit, warm start
    J          = {};
    J(end+1,:) = {'base',0,0,jump(astar),true};
    J(end+1,:) = {'base_cold',0,0,jump(astar),false};
    J(end+1,:) = {'shift-',0,-eps0,jump(astar-eps0),true};
    J(end+1,:) = {'shift+',0,eps0,jump(astar+eps0),true};
    k_check    = unique([2 3 5 10:5:M M]);
    for e = [eps0 s2.eps_check]
        klist = 2:M;
        if e==s2.eps_check
            klist = k_check;
        end
        for k = klist
            bmid           = 0.5*(bgrid(k-1)+bgrid(k));          % grid points 1..k-1 switched on, k not
            bp             = b0*ones(size(tm));
            bp(tm>astar)   = bmid;
            bp(tm>astar+e) = bT;
            J(end+1,:)     = {'dk',k,e,bp,true};                  %#ok<SAGROW>
        end
    end
    nJ = size(J,1);
    C  = nan(nJ,1);
    cv = nan(nJ,1);
    parfor (q=1:nJ,NW)
        Ki = [];
        if J{q,5}
            Ki = Kinit;
        end
        R     = solve_transition_path(Res0,ResT,Tc,J{q,4}(:),num2,"GE",false,[],Ki);
        C(q)  = R.CEG;
        cv(q) = R.conv;
    end

    lab    = J(:,1);
    kk     = cell2mat(J(:,2));
    ee     = cell2mat(J(:,3));
    Cb     = C(strcmp(lab,'base'));
    Cc     = C(strcmp(lab,'base_cold'));
    gshift = (C(strcmp(lab,'shift+')) - C(strcmp(lab,'shift-')))/(2*eps0);      % whole contraction, central
    d1     = nan(M,1);
    d2     = nan(M,1);
    for k=2:M
        q     = find(strcmp(lab,'dk') & kk==k & ee==eps0);
        d1(k) = (C(q)-Cb)/eps0;
        q     = find(strcmp(lab,'dk') & kk==k & ee==s2.eps_check);
        if ~isempty(q)
            d2(k) = (C(q)-Cb)/s2.eps_check;
        end
    end

    KKT.astar      = astar;
    KKT.M          = M;
    KKT.b          = bgrid(1:M);
    KKT.CEG_base   = Cb;
    KKT.noise      = abs(Cb-Cc);
    KKT.grad_shift = gshift;
    KKT.d          = d1;
    KKT.d_check    = d2;
    KKT.n_solves   = nJ;
    KKT.conv_max   = max(cv);
    save(kkt_file,'KKT');
end

%% (2) and (3) Gradient check at a*, then the search from four starting paths

u         = (bgrid(1:M)-b0)/(bT-b0);
Kw0       = struct('Time',O1.Time,'K_t',O1.K_t);
pass_name = {'gradient check','search'};

for pass=1:2

    if pass==1
        T0         = {astar*ones(M,1),'one-step at a*'};
        state_file = fullfile(s2_dir,'S2_gradient_check.mat');
    else
        T0         = {zeros(M,1),'immediate'; 10*u,'linear over 10 years'; 2+12*u.^2,'back-loaded 2..14'; 14*ones(M,1),'one-step at year 14'};
        state_file = fullfile(s2_dir,'S2_search.mat');
    end
    nS = size(T0,1);

    % Resume a finished or interrupted run
    r_start = 1;
    if RESUME && isfile(state_file)
        L = load(state_file,'st','iround','finished');
        if L.finished
            st = L.st;
            if pass==1
                st_check = st;
            end
            continue
        end
        st      = L.st;
        r_start = L.iround+1;
    else
        st = struct('t',T0(:,1),'name',T0(:,2),'W',NaN,'base',[],'phase','B','alpha',[],'trial',[], ...
                    'rej',0,'done',false,'hist',[],'hx',[],'ngrad',0,'g',[],'lambda',[],'diag',[], ...
                    'corr',[],'force',false,'exact',false);
    end
    fprintf('\nSection 2: %s\n',pass_name{pass})

    for iround=r_start:s2.maxrounds

        % (i) Transitions to solve in this round
        % 'B' (initial path) and 'S' (trial step): one GE transition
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
                        Kw = Kw0;
                    else
                        tt = st(s).trial;
                        Kw = st(s).base;
                    end
                    p           = [tt(:); tt(:)+eps0; tt(:)-eps0];
                    p           = p(p>=0 & p<=Tbase(end));
                    Tg          = unique(sort([Tbase(:); p]));
                    Tg          = Tg([true; diff(Tg)>1e-9]);
                    jobs{end+1} = struct('s',s,'kind','GE','tag','ge','Tg',Tg,'bp',path_from_dates(tt,Tg,bgrid,M,b0,bT), ...
                                         'x',interp1(Kw.Time,Kw.K_t,Tg,'linear','extrap'));                       %#ok<SAGROW>
                case 'G'
                    t           = st(s).t;
                    Tg          = st(s).base.Time;
                    N           = numel(Tg)-1;
                    st(s).exact = isempty(st(s).corr) || st(s).force || mod(st(s).ngrad,s2.nRefresh)==0;
                    x0          = Kfr(st(s).base.r_t(2:N));
                    bp0         = path_from_dates(t,Tg,bgrid,M,b0,bT);
                    jobs{end+1} = struct('s',s,'kind','FIX','tag','base','Tg',Tg,'bp',bp0,'x',x0);                %#ok<SAGROW>
                    if st(s).exact
                        for j=1:N-1
                            xj          = x0;
                            xj(j)       = xj(j)+s2.hJ;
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
                R      = solve_transition_path(Res0,ResT,Jq.Tg,Jq.bp,num2,"GE",false,[],Jq.x);
                out{q} = struct('CEG',R.CEG,'conv',R.conv,'outer',R.outer,'Time',Jq.Tg,'K_t',R.K_t, ...
                                'r_t',R.r_t,'Xi_t',R.Xi_t,'W1',R.W1,'W0',R.W0);
            else
                Kg          = [Res0.K; Jq.x(:)];
                numF        = num2;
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
                    if o.CEG>st(s).W+s2.min_gain && o.conv<=1e-6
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
                    % Gradient at the current path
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
                        B          = (Kc-Kb)/s2.hJ;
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
                    proj = @(gg) gg.*~((x<=1e-12 & gg<0) | (t>=s2.tmax & gg>0));
                    pg   = proj(g);
                    errA = NaN;
                    if size(G,2)==2
                        errA = max(abs(proj(G(:,2))-pg));
                    end

                    st(s).g             = g;
                    st(s).lambda        = lambda;
                    st(s).ngrad         = st(s).ngrad+1;
                    st(s).diag          = struct('base_resid',max(abs(Kb-Kfr(base.r_t(2:N)))),'CEG_fix_vs_ge',Cb-base.CEG,'N',N);
                    st(s).hist(end+1,:) = [iround st(s).W t' max(abs(pg)) base.conv];
                    st(s).hx(end+1,:)   = [iround st(s).exact max(abs(pg)) errA];
                    fprintf('round %3d  start %d (%s): W=%.5f  max|pg|=%.2e  exact=%d  distinct dates=%d  t in [%.3f, %.3f]\n', ...
                            iround,s,st(s).name,st(s).W,max(abs(pg)),st(s).exact,numel(uniquetol(t,1e-3,'DataScale',1)),min(t),max(t))
                    if pass==1
                        st(s).done = true;                       % gradient check: one gradient only
                        continue
                    end
                    if st(s).exact
                        st(s).force = false;
                        if max(abs(pg))<s2.gtol
                            st(s).done = true;
                            continue
                        end
                    elseif max(abs(pg))<4*s2.gtol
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
                    tn = min(cumsum(xn),s2.tmax);
                    d  = max(abs(tn-t));
                    if d<=s2.max_move
                        break
                    end
                    al = al*0.95*s2.max_move/d;
                end
                st(s).trial = tn;
            end
        end
        finished = false;
        save(state_file,'st','iround','finished');
    end
    finished = true;
    save(state_file,'st','iround','finished');
    if pass==1
        st_check = st;
    end
end

%% (4) End points and one-step tightenings on one common time grid

common_file = fullfile(s2_dir,'S2_common_grid.mat');

if RESUME && isfile(common_file)
    L  = load(common_file,'CG');
    CG = L.CG;
else
    fprintf('\nSection 2: common time grid\n')
    nS   = numel(st);
    P    = [arrayfun(@(s) st(s).t,1:nS,'UniformOutput',false), arrayfun(@(a) a*ones(M,1),s2.common_a','UniformOutput',false)];
    allt = unique(round(cell2mat(P(:)),6));
    Tg   = unique(sort([Tbase(:); allt]));
    Tg   = Tg([true; diff(Tg)>1e-9]);
    Kin  = interp1(O1.Time,O1.K_t,Tg,'linear','extrap');
    nP   = numel(P);
    W    = zeros(nP,1);
    cv   = zeros(nP,1);
    own  = zeros(nS,1);
    parfor (q=1:nP,NW)
        R     = solve_transition_path(Res0,ResT,Tg,path_from_dates(P{q},Tg,bgrid,M,b0,bT),num2,"GE",false,[],Kin);
        W(q)  = R.CEG;
        cv(q) = R.conv;
    end
    % End points also on their own search grid
    tends = {st.t};
    parfor (s=1:nS,NW)
        ts     = tends{s};
        p      = [ts(:); ts(:)+eps0; ts(:)-eps0];
        p      = p(p>=0 & p<=Tbase(end));
        Tq     = unique(sort([Tbase(:); p]));
        Tq     = Tq([true; diff(Tq)>1e-9]);
        R      = solve_transition_path(Res0,ResT,Tq,path_from_dates(ts,Tq,bgrid,M,b0,bT),num2,"GE",false,[],interp1(O1.Time,O1.K_t,Tq,'linear','extrap'));
        own(s) = R.CEG;
    end
    CG.a        = s2.common_a;
    CG.N        = numel(Tg);
    CG.W_end    = W(1:nS);
    CG.W_own    = own;
    CG.W_oneoff = W(nS+1:end);
    CG.conv_max = max(cv);
    [~,im]      = max(CG.W_oneoff);
    CG.a_best   = CG.a(im);
    save(common_file,'CG');
end

%% Results

fid = fopen(fullfile(s2_dir,'section2_results.txt'),'w');
for fo = [1 fid]
    fprintf(fo,'\nDirectional checks at a* = %.3f (%d GE transitions on one time grid, largest conv %.1e)\n',KKT.astar,KKT.n_solves,KKT.conv_max);
    fprintf(fo,'  Delay grid points k..M by %.2f years: welfare change between %.5f and %.5f pp per year; %d of %d positive\n', ...
            s2.eps0,min(KKT.d(2:end)),max(KKT.d(2:end)),sum(KKT.d(2:end)>0),KKT.M-1);
    fprintf(fo,'  Shift the whole contraction (central difference): %+.5f pp per year\n',KKT.grad_shift);
    ok = ~isnan(KKT.d_check);
    fprintf(fo,'  Linearity: corr(eps = %.2f, eps = %.2f) = %.4f over %d grid points\n',s2.eps0,s2.eps_check,corr(KKT.d(ok),KKT.d_check(ok)),sum(ok));
    gc = st_check(1).g;
    fprintf(fo,'Gradient approximation at a*: max|difference from the directional checks| = %.2e pp per year (shift: %+.5f)\n', ...
            max(abs(gc(2:KKT.M)-KKT.d(2:KKT.M))),gc(1));
    fprintf(fo,'\nTable 2: end points of the search over ordered switch-on dates (CEG on a common grid of %d points)\n',CG.N);
    for s=1:numel(st)
        ts        = st(s).t;
        [uv,~,ic] = uniquetol(ts,1e-3,'DataScale',1);
        cnt       = accumarray(ic,1);
        hx        = st(s).hx;
        conv_ok   = st(s).done && hx(end,2)==1 && hx(end,3)<s2.gtol;
        fprintf(fo,'  %-20s  dates: %s (counts %s)  CEG %.5f  [own grid %.5f; %d gradients; met gtol: %d]\n', ...
                st(s).name,mat2str(uv',4),mat2str(cnt'),CG.W_end(s),CG.W_own(s),st(s).ngrad,conv_ok);
    end
    fprintf(fo,'  Best one-step tightening: all dates at %.2f, CEG %.5f\n',CG.a_best,max(CG.W_oneoff));
    fprintf(fo,'  One-step tightenings on the same grid:');
    for k=1:numel(CG.a)
        fprintf(fo,' %.5f (%.2f)',CG.W_oneoff(k),CG.a(k));
    end
    fprintf(fo,'\n');
end
fclose(fid);

%% (5) Figure

plot_fig_pgsearch85(st,bgrid,M,bT,CG.a_best,figure_dir,FIG_VISIBLE);
