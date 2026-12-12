%% Online Appendix Section 1: implementation paths and prices
% Called from run_appendix.m, which sets the calibration, the grids and the steady states
%
% Figure 1 of the online appendix is saved as Fig2 (the file name the appendix uses)
%
% (1) Paths that reach the terminal limit at year 10 (Table 1, Figure 1(a)-(c)) and linear
%     phase-ins of different lengths (Figure 1(d)), in general equilibrium (GE) and at fixed
%     prices (PE). The phase-in lengths are added to the benchmark time grid, and the limit
%     on each time interval is its value at the end of the interval
% (2) Search for the best path in the family b_t = b0 + (bT-b0)*min(max(t-a,0)/tau,1)^p:
%     a coarse grid over (a,tau,p), then a search from its best point. The time
%     grid adds the dates at which b_t crosses each grid point (make_path.m, scheme 'mid')
% (3) Contractions announced at t = 0 and implemented at tau (dashed lines in Figure 1(d))
% (4) Table 1 and the numbers quoted in the text
% (5) Figure 1

%% Settings for this section

s1.bT        = [-0.5 0];                              % chi = 0.5 and chi = 1
s1.taus      = [1 2.5 5 10 20];                       % Phase-in lengths (added to the time grid)
s1.tau_shape = 10;                                    % Date of the front-loaded, back-loaded and announced paths
% Coarse grid of the search, for each terminal limit in s1.bT
s1.avals     = {[0 2.5 5 7.5 10 15 20 25 30], [0 2.5 5 7.5 10 15 20]};
s1.tauvals   = {[0 2.5 5 10 20 30],          [0 2.5 5 10 20]};
s1.pvals     = [0.5 1 2 4];
% Local search on x = [a, tau, log2(p)]
s1.step0     = [2 2 0.5];                             % Initial steps
s1.steptol   = [0.125 0.125 0.0625];                  % Stop when all steps are below these
s1.imp_tol   = 1e-5;                                  % Smallest improvement in CEG (percentage points)
s1.lo        = [0 0 -2];                              % Bounds: a >= 0, tau >= 0, p in [1/4,16]
s1.hi        = [Inf Inf 4];
s1.maxit     = 60;
% Contractions announced at t = 0
s1.ann_dates = 0:1:20;

s1_dir       = fullfile(output_dir,'section1');
if ~isfolder(s1_dir)
    mkdir(s1_dir);
end
bgrid        = Res0.gridd.b(:);
nB1          = numel(s1.bT);

%% (1) Paths that reach the same terminal limit

paths_file = fullfile(s1_dir,'S1_paths.mat');

if RESUME && isfile(paths_file)
    L     = load(paths_file,'Paths');
    Paths = L.Paths;
else
    fprintf('\nSection 1: paths with the same terminal limit\n')
    Time_paths = unique(sort([Tbase; s1.taus(:)]));
    tn         = Time_paths(2:end);                  % right end of each interval

    % Job list: terminal limit, label, path of the limit as a function of t
    job_bT    = [];
    job_label = {};
    job_f     = {};
    for ib=1:nB1
        bT               = s1.bT(ib);
        Dl               = bT-b0;
        job_bT(end+1)    = bT;                                   %#ok<SAGROW>
        job_label{end+1} = 'immediate';                          %#ok<SAGROW>
        job_f{end+1}     = @(t) bT+0*t;                          %#ok<SAGROW>
        for tau = s1.taus
            job_bT(end+1)    = bT;                               %#ok<SAGROW>
            job_label{end+1} = sprintf('linear_%g',tau);         %#ok<SAGROW>
            job_f{end+1}     = @(t) b0+Dl*min(t/tau,1);          %#ok<SAGROW>
        end
    end
    % Front-loaded, back-loaded and announced paths, reaching bT at tau_shape
    % (members of the family searched in step (2) below: p = 1/2, p = 2, and a = tau_shape with tau = 0)
    bT                     = s1.bT(1);
    Dl                     = bT-b0;
    tau                    = s1.tau_shape;
    job_bT(end+1:end+3)    = bT;
    job_label(end+1:end+3) = {sprintf('front_%g',tau),sprintf('back_%g',tau),sprintf('announce_%g',tau)};
    job_f(end+1:end+3)     = {@(t) b0+Dl*(min(t/tau,1)).^0.5, ...
                              @(t) b0+Dl*(min(t/tau,1)).^2, ...
                              @(t) b0+Dl*(t>=tau)};

    % Every job in GE and PE
    nJ    = numel(job_bT);
    modes = ["GE","PE"];
    PR    = cell(2*nJ,1);
    parfor (k=1:2*nJ,NW)
        j     = ceil(k/2);
        mode  = modes(2-mod(k,2));
        L     = load(ss_name(char(mode),job_bT(j),stil),'Res');
        ResT  = L.Res;
        f     = job_f{j};
        R     = solve_transition_path(Res0,ResT,Time_paths,f(tn),num,mode,false);
        PR{k} = struct('label',job_label{j},'bT',job_bT(j),'mode',char(mode),'CEG',R.CEG, ...
                        'Time',R.Time,'b_path',R.b_path,'r_t',R.r_t,'w_t',R.w_t,'w0',R.w0, ...
                        'K_t',R.K_t,'C_t',R.C_t,'conv',R.conv,'outer',R.outer);
        fprintf('%s %-12s bT=% .2f: CEG=% .5f conv=%.1e outer=%d\n',char(mode),job_label{j},job_bT(j),R.CEG,R.conv,R.outer)
    end
    Paths = [PR{:}];
    save(paths_file,'Paths');
end

% Pick one path by mode, terminal limit and label
pick = @(mode,bT,lab) Paths(strcmp({Paths.mode},mode) & abs([Paths.bT]-bT)<1e-12 & strcmp({Paths.label},lab));

%% (2) Search over the path family, for each terminal limit

Opt = struct('bT',cell(nB1,1),'theta',[],'CEG',[],'Time',[],'K_t',[],'H',[],'grid_theta',[],'grid_CEG',[]);

for ib=1:nB1

    bT          = s1.bT(ib);
    search_file = fullfile(s1_dir,sprintf('S1_search_bT_%.2f.mat',bT));

    if RESUME && isfile(search_file)
        L       = load(search_file,'O');
        Opt(ib) = L.O;
        continue
    end

    L    = load(ss_name('GE',bT,stil),'Res');
    ResT = L.Res;

    % Coarse grid: one-step contractions (tau = 0) first, then phase-ins
    J0 = [];
    J1 = [];
    for a = s1.avals{ib}
        J0(end+1,:) = [a 0 1];                                   %#ok<SAGROW>
        for tau = s1.tauvals{ib}(s1.tauvals{ib}>0)
            for p = s1.pvals
                J1(end+1,:) = [a tau p];                         %#ok<SAGROW>
            end
        end
    end
    n0 = size(J0,1);
    n1 = size(J1,1);

    % Stage A: one-step contractions, initial guess linear between the steady states
    fprintf('\nSection 1: coarse grid, bT=%.2f (%d paths)\n',bT,n0+n1)
    CEG0  = zeros(n0,1);
    conv0 = zeros(n0,1);
    WK    = cell(n0,1);
    parfor (k=1:n0,NW)
        [Time,bp] = make_path(J0(k,:),b0,bT,Tbase,bgrid,'mid');
        R         = solve_transition_path(Res0,ResT,Time,bp,num,"GE",false,[],[]);
        CEG0(k)   = R.CEG;
        conv0(k)  = R.conv;
        WK{k}     = struct('Time',R.Time,'K_t',R.K_t);
    end

    % Stage B: phase-ins, starting from the one-step contraction nearest to a + tau*p/(p+1)
    CEG1  = zeros(n1,1);
    conv1 = zeros(n1,1);
    WK1   = cell(n1,1);
    Wa    = J0(:,1);
    parfor (k=1:n1,NW)
        th        = J1(k,:);
        [~,iw]    = min(abs(Wa-(th(1) + th(2)*th(3)/(th(3)+1))));
        [Time,bp] = make_path(th,b0,bT,Tbase,bgrid,'mid');
        Kinit     = interp1(WK{iw}.Time(:),WK{iw}.K_t(:),Time,'linear','extrap');
        R         = solve_transition_path(Res0,ResT,Time,bp,num,"GE",false,[],Kinit);
        CEG1(k)   = R.CEG;
        conv1(k)  = R.conv;
        WK1{k}    = struct('Time',R.Time,'K_t',R.K_t);
    end
    grid_theta = [J0; J1];
    grid_CEG   = [CEG0; CEG1];
    [~,igb]    = max(grid_CEG);
    fprintf('Best on the grid: a=%.2f tau=%.2f p=%.2f, CEG=%.5f (largest conv %.1e)\n', ...
            grid_theta(igb,:),grid_CEG(igb),max([conv0;conv1]))

    % Local search on x = [a, tau, log2(p)], starting from the best grid point. Each step solves
    % the (up to) 6 neighbors, x +/- step in one coordinate, starting from the capital path of
    % the current point. Move to the best neighbor if it raises welfare by more than imp_tol;
    % otherwise halve the steps
    toth  = @(x) [x(1) x(2) 2^x(3)];
    key   = @(x) sprintf('a%08.4f_tau%08.4f_lp%+07.4f',x(1),x(2),x(3));
    cache = containers.Map();                                    % every path solved in the search
    x     = [grid_theta(igb,1) grid_theta(igb,2) log2(grid_theta(igb,3))];
    WKall = [WK; WK1];
    Kw    = WKall{igb};                                          % start from the grid solution itself

    [Time,bp]     = make_path(toth(x),b0,bT,Tbase,bgrid,'mid');
    Kinit         = interp1(Kw.Time(:),Kw.K_t(:),Time,'linear','extrap');
    R             = solve_transition_path(Res0,ResT,Time,bp,num,"GE",false,[],Kinit);
    Rc            = struct('CEG',R.CEG,'conv',R.conv,'Time',R.Time,'K_t',R.K_t);
    cache(key(x)) = Rc;
    fx            = Rc.CEG;
    step          = s1.step0;
    H             = [x fx Rc.conv 0];                            % history: x, CEG, conv, iteration
    fprintf('Start: a=%.3f tau=%.3f p=%.3f CEG=%.6f\n',toth(x),fx)

    for it=1:s1.maxit
        % Neighbors of the current point
        C = [];
        for d=1:3
            for sgn=[-1 1]
                xc    = x;
                xc(d) = min(max(x(d)+sgn*step(d),s1.lo(d)),s1.hi(d));
                if all(abs(xc-x)<1e-12) || (d==3 && x(2)==0)     % p is irrelevant for a one-step contraction
                    continue
                end
                C(end+1,:) = xc;                                 %#ok<SAGROW>
            end
        end
        C     = unique(C,'rows');
        nc    = size(C,1);
        isnew = ~cellfun(@(k) isKey(cache,k),cellfun(key,num2cell(C,2),'UniformOutput',false));
        Cn    = C(isnew,:);
        Rn    = cell(size(Cn,1),1);
        Kw    = struct('Time',Rc.Time,'K_t',Rc.K_t);
        parfor (k=1:size(Cn,1),NW)
            [Time,bp] = make_path(toth(Cn(k,:)),b0,bT,Tbase,bgrid,'mid');
            Kinit     = interp1(Kw.Time(:),Kw.K_t(:),Time,'linear','extrap');
            R         = solve_transition_path(Res0,ResT,Time,bp,num,"GE",false,[],Kinit);
            Rn{k}     = struct('CEG',R.CEG,'conv',R.conv,'Time',R.Time,'K_t',R.K_t);
        end
        for k=1:size(Cn,1)
            cache(key(Cn(k,:))) = Rn{k};
        end
        fc = zeros(nc,1);
        cc = zeros(nc,1);
        for k=1:nc
            Rk    = cache(key(C(k,:)));
            fc(k) = Rk.CEG;
            cc(k) = Rk.conv;
        end
        H       = [H; C fc cc it*ones(nc,1)];                    %#ok<AGROW>
        [fb,kb] = max(fc);
        if fb>fx+s1.imp_tol
            x  = C(kb,:);
            fx = fb;
            Rc = cache(key(x));
            fprintf('it %2d: move to a=%.3f tau=%.3f p=%.3f, CEG=%.6f\n',it,toth(x),fx)
        else
            step = step/2;
            if all(step<s1.steptol)
                break
            end
        end
    end

    O.bT         = bT;
    O.theta      = toth(x);
    O.CEG        = fx;
    O.Time       = Rc.Time;
    O.K_t        = Rc.K_t;
    O.H          = H;
    O.grid_theta = grid_theta;
    O.grid_CEG   = grid_CEG;
    Opt(ib)      = O;
    save(search_file,'O');
    fprintf('Best path, bT=%.2f: a=%.3f tau=%.3f p=%.3f, CEG=%.6f (%d paths in the search)\n', ...
            bT,O.theta,O.CEG,size(H,1))
end

%% (3) Contractions announced at t = 0 and implemented at tau

ann_file = fullfile(s1_dir,'S1_announced.mat');

if RESUME && isfile(ann_file)
    L   = load(ann_file,'Ann');
    Ann = L.Ann;
else
    fprintf('\nSection 1: announced contractions\n')
    Ann = struct('bT',cell(nB1,1),'tau',[],'GE',[],'PE',[],'opt_a',[],'opt_GE',[],'opt_PE',[]);
    nA  = numel(s1.ann_dates);
    for ib=1:nB1
        bT      = s1.bT(ib);
        L       = load(ss_name('GE',bT,stil),'Res');
        ResT_GE = L.Res;
        L       = load(ss_name('PE',bT,stil),'Res');
        ResT_PE = L.Res;
        Kw      = struct('Time',Opt(ib).Time,'K_t',Opt(ib).K_t);
        dates   = s1.ann_dates;
        ge      = zeros(1,nA);
        pe      = zeros(1,nA);
        % GE starts from the capital path of the best path; PE has no capital iteration
        parfor (k=1:nA,NW)
            [Time,bp] = make_path([dates(k) 0 1],b0,bT,Tbase,bgrid,'mid');
            Kinit     = interp1(Kw.Time(:),Kw.K_t(:),Time,'linear','extrap');
            R         = solve_transition_path(Res0,ResT_GE,Time,bp,num,"GE",false,[],Kinit);
            ge(k)     = R.CEG;
            R         = solve_transition_path(Res0,ResT_PE,Time,bp,num,"PE",false,[],[]);
            pe(k)     = R.CEG;
        end
        [Time,bp]      = make_path(Opt(ib).theta,b0,bT,Tbase,bgrid,'mid');
        R              = solve_transition_path(Res0,ResT_PE,Time,bp,num,"PE",false,[],[]);
        Ann(ib).bT     = bT;
        Ann(ib).tau    = dates;
        Ann(ib).GE     = ge;
        Ann(ib).PE     = pe;
        Ann(ib).opt_a  = Opt(ib).theta(1);
        Ann(ib).opt_GE = Opt(ib).CEG;
        Ann(ib).opt_PE = R.CEG;
    end
    save(ann_file,'Ann');
end

%% (4) Table 1 and the numbers quoted in the text

tau      = s1.tau_shape;
tab_lab  = {sprintf('front_%g',tau),sprintf('linear_%g',tau),sprintf('back_%g',tau),sprintf('announce_%g',tau)};
tab_name = {'Front-loaded','Linear','Back-loaded','Preannounced one-step'};
fid      = fopen(fullfile(s1_dir,'section1_results.txt'),'w');
for out = [1 fid]
    fprintf(out,'\nTable 1: transition CEG when the operative limit reaches %.1f in year %g\n',s1.bT(1),tau);
    fprintf(out,'%-22s %8s %8s\n','Path','GE','PE');
    for k=1:numel(tab_lab)
        fprintf(out,'%-22s %8.2f %8.2f\n',tab_name{k},pick('GE',s1.bT(1),tab_lab{k}).CEG,pick('PE',s1.bT(1),tab_lab{k}).CEG);
    end
    fprintf(out,'\nImmediate contraction, chi = %.1f: GE %.2f\n',s1.bT(1)-b0,pick('GE',s1.bT(1),'immediate').CEG);
    for ib=1:nB1
        fprintf(out,'Best path in the family, chi = %.1f: a = %.3f, tau = %.3f, p = %.3f, CEG = %.4f\n', ...
                s1.bT(ib)-b0,Opt(ib).theta,Opt(ib).CEG);
    end
    % Every path in Figure 1(d): positive in GE, negative in PE
    ge_d = [];
    pe_d = [];
    for ib=1:nB1
        for lab = [{'immediate'}, arrayfun(@(t) sprintf('linear_%g',t),s1.taus,'UniformOutput',false)]
            ge_d(end+1) = pick('GE',s1.bT(ib),lab{1}).CEG;       %#ok<SAGROW>
            pe_d(end+1) = pick('PE',s1.bT(ib),lab{1}).CEG;       %#ok<SAGROW>
        end
        ge_d = [ge_d Ann(ib).GE Ann(ib).opt_GE];                 %#ok<AGROW>
        pe_d = [pe_d Ann(ib).PE Ann(ib).opt_PE];                 %#ok<AGROW>
    end
    for lab = {sprintf('front_%g',tau),sprintf('back_%g',tau)}
        ge_d(end+1) = pick('GE',s1.bT(1),lab{1}).CEG;           %#ok<SAGROW>
        pe_d(end+1) = pick('PE',s1.bT(1),lab{1}).CEG;           %#ok<SAGROW>
    end
    fprintf(out,'Paths in Figure 1(d): smallest GE CEG %.4f, largest PE CEG %.4f\n',min(ge_d),max(pe_d));
end
fclose(fid);

%% (5) Figure 1

plot_fig2(Paths,Ann,Res0,s1.tau_shape,figure_dir,FIG_VISIBLE);
