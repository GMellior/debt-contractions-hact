%% Online Appendix Section 7: aggregate shocks, credit regimes
% Called from run_appendix.m. Runs in the main MATLAB session, as the original code did
%
% Krusell-Smith economy with the households and firm of the paper and two credit regimes: loose
% (b >= -1) and tight (b >= -0.5, with S >= stil below -0.5). The economy switches from loose
% to tight at rate lam(1) and back at rate lam(2). Households forecast the aggregate states with
% a perceived law of motion by regime (code in src/regimes)
%
% (1) Deterministic steady states of both regimes on the regime wealth grid, and the
%     perfect-foresight tightening of the paper on the 0.05-year step of the simulation
% (2) Krusell-Smith fixed points for five laws of motion (Table 7): in log K; in log K and the
%     mass below -0.5; in log K and aggregate debt D; with D log K; and the nodal rule in (K, D).
%     Robustness of the rule in (log K, D): two other regime draws, a 6000-year sample, wealth
%     grids with 330 and 500 points
% (3) Rare-switch checks against perfect foresight
% (4) Zero switching rates: the regime HJB reproduces the steady-state solver. Risky loose
%     steady state and responses to a crunch
% (5) Perfect-foresight tightening from the risky loose steady state, to separate the effect of
%     the starting distribution
% (6) Regressions of the drift of K on other moments of the distribution
% Results in section7_results.txt and Figure 4 (fig_regimes)

%% Settings for this section

s7.blim       = [-1 -0.5];                          % Limit in the loose and tight regimes
s7.lam        = [1/15 1/5];                         % Switching rates: loose to tight, tight to loose
s7.I          = 230;                                % Wealth grid: points
s7.bmax       = 100;                                % ... upper bound
s7.db0        = 0.0125;                             % ... step on [-1, bdense]
s7.bdense     = 0;
s7.dt         = 0.05;                               % Time step of the simulation (years)
s7.Tsim       = 3000;                               % Simulated years
s7.burn       = 200;                                % Discarded years
s7.seed       = 20261122;                           % Seed of the regime draw
s7.plm_tol    = 2e-6;                               % Stop when the perceived drifts change by less than this
s7.plm_maxit  = 80;
s7.relax      = 0.5;                                % Weight on the new estimate of the law of motion
s7.Kgrid      = linspace(3.69,3.77,9)';             % Aggregate grid: K
s7.mgrid      = linspace(0.35,0.46,6)';             % ... mass below -0.5
s7.Dgrid      = linspace(0.395,0.465,6)';           % ... aggregate debt D
s7.seeds      = [1 7];                              % Robustness: other regime draws
s7.Tlong      = 6000;                               % ... longer sample
s7.grids      = {330, 0.00625, linspace(3.685,3.765,9)'; ...
                 500, 0.005,   linspace(3.675,3.755,9)'};   % ... finer wealth grids: I, db0, K grid
s7.Dgrid_fine = linspace(0.39,0.47,6)';             % ... D grid on the finer wealth grids
s7.val_Kgrid  = (3.67:0.01:3.86)';                  % Rare-switch checks: K grid
s7.eps_val    = [1e-2 1e-4];                        % ... switching rates, rule in (log K, D) (Figure 4(c))
s7.hz         = [1 2 5 10 20];                      % Years after a crunch reported

s7_dir = fullfile(output_dir,'section7');
if ~isfolder(s7_dir)
    mkdir(s7_dir);
end

% Parameters of the regime economy: the paper's calibration, the regimes and the numerics
P7.par                   = par;
P7.inc                   = inc;
P7.reg.blim              = s7.blim;
P7.reg.lam               = s7.lam;
P7.reg.stil              = stil;
P7.grid.I                = s7.I;
P7.grid.bmax             = s7.bmax;
P7.grid.db0              = s7.db0;
P7.grid.bdense           = s7.bdense;
P7.agg.Kgrid             = linspace(3.64,3.86,12)';
P7.agg.mgrid             = [];
P7.agg.spec              = 'K';
P7.num.c_min             = 0.001;
P7.num.Delta             = 1000;                    % HJB pseudo-time step
P7.num.hjb_tol           = 1e-8;
P7.num.hjb_maxit         = 300;
P7.num.dt                = s7.dt;
P7.num.Tsim              = s7.Tsim;
P7.num.burn              = s7.burn;
P7.num.seed              = s7.seed;
P7.num.plm_tol           = s7.plm_tol;
P7.num.plm_maxit         = s7.plm_maxit;
P7.num.relax             = s7.relax;
P7.ssnum.market_tol       = 1e-8;                   % Steady-state and perfect-foresight solvers
P7.ssnum.market_maxit     = 180;
P7.ssnum.r_lower          = -0.01;
P7.ssnum.r_upper          = par.rho;
P7.ssnum.hjb_tol          = 1e-9;
P7.ssnum.hjb_maxit        = 500;
P7.ssnum.Delta            = 1000;
P7.ssnum.c_min            = P7.num.c_min;
P7.ssnum.transition_tol   = 1e-7;
P7.ssnum.transition_maxit = 500;
P7.ssnum.relax            = 0.9;
P7.ssnum.accel            = 'anderson';
PD7                       = P7;
PD7.agg.xname             = 'debt';                 % second aggregate state: aggregate debt D

ss7_name = @(Pg) fullfile(ss_dir,sprintf('SS_regimes_I%d_db%.4f.mat',Pg.grid.I,Pg.grid.db0));
Time7    = unique([(0:s7.dt:600)'; linspace(600,2000,141)']);    % 0.05-year step to 600 years
N7       = numel(Time7)-1;

%% (1) Steady states and the perfect-foresight tightening

G7  = ar_grid(P7);
SS7 = ar_steady_states(P7,G7,ss7_name(P7),RESUME);

pf_file = fullfile(s7_dir,'S7_pf_tighten.mat');
if RESUME && isfile(pf_file)
    L   = load(pf_file,'PFf');
    PFf = L.PFf;
else
    fprintf('\nSection 7: perfect-foresight tightening\n')
    R   = solve_transition_path(SS7.R0,SS7.RT,Time7,s7.blim(2)*ones(N7,1),P7.ssnum,"GE",true);
    PFf = struct('Time',Time7,'K',R.K_t,'m',R.legacy_mass,'conv',R.conv);
    save(pf_file,'PFf');
end

%% (2) Krusell-Smith fixed points

KS.K     = ar_run_ks(P7, G7,SS7,'K',    s7.Kgrid,[],      'K',    s7_dir,RESUME);
KS.Km    = ar_run_ks(P7, G7,SS7,'Km',   s7.Kgrid,s7.mgrid,'Km',   s7_dir,RESUME);
KS.KD    = ar_run_ks(PD7,G7,SS7,'Km',   s7.Kgrid,s7.Dgrid,'KD',   s7_dir,RESUME);
KS.KDx   = ar_run_ks(PD7,G7,SS7,'Kmx',  s7.Kgrid,s7.Dgrid,'KDx',  s7_dir,RESUME);
KS.KDhat = ar_run_ks(PD7,G7,SS7,'KDhat',s7.Kgrid,s7.Dgrid,'KDhat',s7_dir,RESUME);

% Robustness of the rule in (log K, D)
rob_tags = {'KD'};
for sd = s7.seeds
    Pr          = PD7;
    Pr.num.seed = sd;
    tg          = sprintf('KD_seed%d',sd);
    KS.(tg)     = ar_run_ks(Pr,G7,SS7,'Km',s7.Kgrid,s7.Dgrid,tg,s7_dir,RESUME);
    rob_tags{end+1} = tg;                                                      %#ok<SAGROW>
end
Pr          = PD7;
Pr.num.Tsim = s7.Tlong;
tg          = sprintf('KD_T%d',s7.Tlong);
KS.(tg)     = ar_run_ks(Pr,G7,SS7,'Km',s7.Kgrid,s7.Dgrid,tg,s7_dir,RESUME);
rob_tags{end+1} = tg;
for ig=1:size(s7.grids,1)
    Pr          = PD7;
    Pr.grid.I   = s7.grids{ig,1};
    Pr.grid.db0 = s7.grids{ig,2};
    Gr          = ar_grid(Pr);
    SSr         = ar_steady_states(Pr,Gr,ss7_name(Pr),RESUME);
    tg          = sprintf('KD_I%d',Pr.grid.I);
    KS.(tg)     = ar_run_ks(Pr,Gr,SSr,'Km',s7.grids{ig,3},s7.Dgrid_fine,tg,s7_dir,RESUME);
    rob_tags{end+1} = tg;                                                      %#ok<SAGROW>
end

%% (3) Rare-switch checks

[W7,xn7]   = ar_moment_weights(G7);
DL         = SS7.R0.mass_nodes'*W7(:,2);                     % aggregate debt, deterministic loose steady state
DT         = SS7.RT.mass_nodes'*W7(:,2);                     % ... tight
Dg_val     = linspace(DT-0.01,DL+0.01,8)';
VAL.fig    = cell(1,numel(s7.eps_val));
for ie=1:numel(s7.eps_val)
    tg          = sprintf('KD_e%d',round(-log10(s7.eps_val(ie))));
    VAL.fig{ie} = ar_validation(PD7,G7,SS7,s7.eps_val(ie),'Km',s7.val_Kgrid,Dg_val,tg,PFf,s7_dir,RESUME);
end

%% (4) Zero switching rates; risky loose steady state and crunch responses

risky_file = fullfile(s7_dir,'S7_risky.mat');
if RESUME && isfile(risky_file)
    L   = load(risky_file,'RSK','CK');
    RSK = L.RSK;
    CK  = L.CK;
else
    fprintf('\nSection 7: zero switching rates, risky steady states and crunch responses\n')
    CK  = ar_check_zero_rates(KS.KD.P,G7,SS7);
    RSK = struct();
    for tg = [{'KDhat'}, rob_tags]
        RSK.(tg{1}) = ar_risky(KS.(tg{1}),PFf);
    end
    save(risky_file,'RSK','CK');
end

%% (5) Perfect-foresight tightening from the risky loose steady state

decomp_file = fullfile(s7_dir,'S7_decomp.mat');
if RESUME && isfile(decomp_file)
    L  = load(decomp_file,'DC');
    DC = L.DC;
else
    fprintf('\nSection 7: perfect foresight from the risky loose steady state\n')
    % A: from the deterministic loose steady state, against it
    numA    = P7.ssnum;
    numA.g0 = SS7.R0.dens.*G7.baydelta;
    A       = solve_transition_path(SS7.R0,SS7.RT,Time7,s7.blim(2)*ones(N7,1),numA,"GE",true);
    % B: from the risky loose steady state, against staying loose from it
    numB    = P7.ssnum;
    numB.g0 = RSK.KD.g_rss;
    Bt      = solve_transition_path(SS7.R0,SS7.RT,Time7,s7.blim(2)*ones(N7,1),numB,"GE",true);
    Bs      = solve_transition_path(SS7.R0,SS7.R0,Time7,s7.blim(1)*ones(N7,1),numB,"GE",true);
    DC.hz    = s7.hz;
    DC.A     = interp1(Time7,100*(log(A.K_t)-log(SS7.R0.K)),s7.hz);
    DC.B     = interp1(Time7,100*(log(Bt.K_t)-log(Bs.K_t)),s7.hz);
    DC.start = DC.B-DC.A;
    DC.K_A   = A.K_t;
    DC.K_Bt  = Bt.K_t;
    DC.K_Bs  = Bs.K_t;
    DC.conv  = [A.conv Bt.conv Bs.conv];
    save(decomp_file,'DC');
end

%% (6) Drift of K and other moments of the distribution (law of motion in log K)

S1   = KS.K.Sim;
sp1  = KS.K.spath;
nT1  = numel(sp1);
Kt1  = S1.K(1:nT1);
dK1  = diff(S1.K)/s7.dt;
R2f  = @(X,y) 1-var(y-X*(X\y))/var(y);
R2mom = zeros(numel(S1.xnames),2);
for i=1:numel(S1.xnames)
    x = S1.xall(1:nT1,i);
    for s=1:2
        k          = KS.K.sel & sp1==s;
        Xr         = [ones(sum(k),1) log(Kt1(k)) x(k)];
        R2mom(i,s) = R2f(Xr,dK1(k));
    end
end

%% Results

sdlogK = @(S) 100*std(log(S.Sim.K([S.sel; false])));
fid    = fopen(fullfile(s7_dir,'section7_results.txt'),'w');
for fo = [1 fid]
    fprintf(fo,'\nCredit regimes: limits %g / %g, switching rates %.4f (loose to tight) and %.4f (tight to loose), S~ = %g\n', ...
            s7.blim,s7.lam,stil);
    fprintf(fo,'Wealth grid %d points (step %g on [-1, 0]); aggregate grid %d points in K and %d in D; %d years, dt = %g, burn-in %d years\n', ...
            G7.I,s7.db0,numel(s7.Kgrid),numel(s7.Dgrid),s7.Tsim,s7.dt,s7.burn);
    fprintf(fo,'Deterministic steady states on this grid: loose K %.5f, r %.3f%%; tight K %.5f, r %.3f%%\n', ...
            SS7.R0.K,100*SS7.R0.r,SS7.RT.K,100*SS7.RT.r);
    fprintf(fo,'Zero switching rates: loose K %.10f vs %.10f (max |dV| %.1e); tight K %.10f vs %.10f (max |dV| %.1e)\n',CK');

    % Table 7
    fprintf(fo,'\nTable 7: accuracy of the law of motion\n');
    fprintf(fo,'  %-28s %-16s %-10s %-10s %-12s %s\n','law of motion, by regime','R2 of dK/dt','DH max','DH mean','max / sd','(iterations; sd of 100 log K)');
    tabs = {'K','linear in log K'; 'Km','linear in log K and m'; 'KD','linear in log K and D'; 'KDx','  with D log K'; 'KDhat','nodal rule in (K,D)'};
    for i=1:size(tabs,1)
        S = KS.(tabs{i,1});
        fprintf(fo,'  %-28s %.3f, %.3f     %-10.3f %-10.3f %-12.2f (%d; %.4f)\n',tabs{i,2},S.est.R2K,S.DH.maxK,S.DH.meanK, ...
                S.DH.maxK/sdlogK(S),S.iters,sdlogK(S));
    end

    % Moments
    fprintf(fo,'\nR2 of dK/dt on [1, log K, x], simulation with the law of motion in log K (loose, tight)\n');
    R2b = zeros(1,2);
    for s=1:2
        k      = KS.K.sel & sp1==s;
        R2b(s) = R2f([ones(sum(k),1) log(Kt1(k))],dK1(k));
    end
    fprintf(fo,'  %-8s %.4f %.4f\n','none',R2b);
    for i=1:numel(S1.xnames)
        fprintf(fo,'  %-8s %.4f %.4f\n',S1.xnames{i},R2mom(i,:));
    end

    % Rare switches
    fprintf(fo,'\n');
    for ie=1:numel(VAL.fig)
        fprintf(fo,'Rare switches (eps = %g), rule in (log K, D): max gap in 100 log K over 600 years %.4f; mass below -0.5 %.4f pp; %d iterations\n', ...
                VAL.fig{ie}.eps,VAL.fig{ie}.maxeK,VAL.fig{ie}.maxem,VAL.fig{ie}.iters);
    end

    % Results
    R5 = RSK.KD;
    q5 = @(y) interp1(R5.t,y,s7.hz);
    fprintf(fo,'\nRisky loose steady state (rule in (log K, D)): K %.5f, %+.3f%% vs deterministic; r %.3f%% vs %.3f%%\n', ...
            R5.rss_L(1),R5.dK,100*R5.r(2),100*R5.r(1));
    fprintf(fo,'Responses of 100 log K at t = %s\n',mat2str(s7.hz));
    fprintf(fo,'  crunch not yet ended         %s   (inside the visited (K, D) set until t = %.1f)\n',sprintf('%8.3f',q5(R5.irf_perm)),R5.perm_exit);
    fprintf(fo,'  crunch ends after 5 years    %s\n',sprintf('%8.3f',q5(R5.irf_c5)));
    fprintf(fo,'  perfect foresight, permanent %s\n',sprintf('%8.3f',q5(R5.irf_pf)));
    fprintf(fo,'  PF from the risky loose SS   %s   (difference from PF: %s)\n',sprintf('%8.3f',DC.B),sprintf('%8.3f',DC.start));
    Rh   = RSK.KDhat;
    qh   = @(y) interp1(Rh.t,y,s7.hz);
    d_ss = Rh.dK-R5.dK;                                                          % risky loose steady state
    d_ir = [qh(Rh.irf_perm)-q5(R5.irf_perm); qh(Rh.irf_c5)-q5(R5.irf_c5)];       % responses at s7.hz
    i5   = s7.hz==5;
    fprintf(fo,'Nodal rule vs (log K, D): risky loose SS %+.3f%% vs %+.3f%%; largest change in the results in the text (risky SS, responses at t = 5) %.4f pp; at all t = %s, %.4f pp\n', ...
            Rh.dK,R5.dK,max(abs([d_ss; d_ir(:,i5)])),mat2str(s7.hz),max(abs([d_ss; d_ir(:)])));

    % Robustness
    fprintf(fo,'\nRobustness of the rule in (log K, D): increase in loose-regime capital (risky vs deterministic)\n');
    for i=1:numel(rob_tags)
        S = KS.(rob_tags{i});
        fprintf(fo,'  %-9s I=%d seed %-9d %d years | %d iterations | DH max %.3f mean %.3f | %+.3f%%\n',rob_tags{i},S.G.I, ...
                S.P.num.seed,S.P.num.Tsim,S.iters,S.DH.maxK,S.DH.meanK,RSK.(rob_tags{i}).dK);
    end
    fprintf(fo,'  range: %.3f%% to %.3f%%\n',min(cellfun(@(t) RSK.(t).dK,rob_tags)),max(cellfun(@(t) RSK.(t).dK,rob_tags)));
end
fclose(fid);

%% Figure 4

plot_fig_regimes(KS.K,KS.KD,PFf,VAL.fig,RSK.KD,figure_dir,FIG_VISIBLE);
