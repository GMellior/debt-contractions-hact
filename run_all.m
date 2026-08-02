%% Replication of results
% All calibration and numerical settings are collected in this script
% Change the values below directly, then run the script
%
% The code first computes all terminal steady states, then all transitions
% If USE_PARALLEL=true, each of those two batches is run with parfor

clear
close all
clc

REPO_ROOT    = fileparts(mfilename('fullpath'));
addpath(fullfile(REPO_ROOT,'src'));

%% User settings

% Parallel or serial run
USE_PARALLEL = true;                              % false runs ordinary FOR loops
NUM_WORKERS  = [];                                % [] lets MATLAB choose
RESUME       = true;                              % reuse existing MAT files
FIG_VISIBLE  = 'on';                              % 'off' if no need to see the figure

% Debt-limit experiments
b0           = -1;                                 % Initial debt limit     
chi          = [(0.1:0.1:1.2), (1.25:0.025:1.4)];  % Magnitude of debt limit change
bT_values    = b0 + chi.*abs(b0);
stil_values  = [0.0001 0.0005];                    % \tilde{S}
modes        = ["GE","PE"];                        % General and partial equilibrium
benchmark_bT = -0.5;                               % Benchmark chi

% Wealth grid 
I             = 401; % 541;                        % Grid points
bmax          = 100;                               % Upper bound
grid_growth   = 0.01;                              % Step size growth rate
exact_anchors = 1;                                 % If = 0, Grid must hit exactly bT

% Transition horizon and fine time grid with a long tail
T              = 2000;                            % End period (left very large, can be made smaller)
eval_times     = [25 100];                        % Snapshots of CDF
%%% Fine time grid
% long_tail      = exp(linspace(log(152),log(T),100))';
% long_tail(end) = T;
% Time           = [0; ...
%                   0.001; ...
%                   (0.025 :0.025:2)'; ...
%                   (2.05  :0.05 :10)'; ...
%                   (10.125:0.125:25)'; ...
%                   (25.25 :0.25 :50)'; ...
%                   (50.5  :0.5  :75)'; ...
%                   (76    :1    :100)'; ...
%                   (102   :2    :150)'; ...
%                   long_tail; ...
%                   eval_times(:); ...
%                   T];
%%% Coarse time grid
tg            = 0.025;
perds0        = 321;
Time          = [0;0.001 + (T-0.001).*(((1+tg).^(1:perds0)'-1)/((1+tg).^perds0-1));eval_times(:)];
%%%
Time          = unique(sort(Time));
Time          = Time(Time>=0 & Time<=T);
perds         = numel(Time);
Tgrid         = strcat('T',num2str(T),'_perds',num2str(perds));

% Preferences, technology, and income process
par.alpha     = 0.36;                           % Capital share
par.Aprod     = 0.273;                          % TFP
par.delta     = 0.08;                           % Depreciation
par.sigma     = 2;                              % CRRA coefficient
par.constant  = 0;                              % Utility constant/shift
% Transition matrix
P             = [0.992 0.008 0; ...
                 0.009 0.980 0.011; ...
                 0     0.083 0.917];
inc.Aswitch0  = P-eye(3);
inc.z         = [1;5.29;46.55];                 % Labor efficiency
inc.beta      = 0.8917;                         % Discrete time discount factor
stationary_z  = expm(inc.Aswitch0)^1000;        % Labor stationary efficiency shares
inc.avgZ      = stationary_z(1,:)*inc.z;        % E[z]
par.rho       = 1/inc.beta-1;                   % Discount rate

% Numerical tolerances
num.market_tol       = 1e-6;
num.market_maxit     = 180;
num.r_lower          = -0.01;
num.r_upper          = par.rho;
num.hjb_tol          = 1e-7;
num.hjb_maxit        = 500;
num.Delta            = 1000;
num.c_min            = 0.001;                   % Consumption floor (does not bind in the experiments considered)
num.transition_tol   = 1e-6;
num.transition_maxit = 500;
num.relax            = 0.9;
num.step_hjb_tol     = 1e-8;
num.step_hjb_maxit   = 100;

%% Folders and common wealth grid
output_dir = fullfile(REPO_ROOT,'output');
figure_dir = fullfile(REPO_ROOT,'figures');
if ~isfolder(output_dir)
    mkdir(output_dir); 
end
if ~isfolder(figure_dir)
    mkdir(figure_dir); 
end

% If exact_anchors = 1, then every terminal debt limit is inserted as an exact node of the otherwise
% exponential grid. Otherwise, its just an exponential grid where bT may
% not lie exactly on the chosen anchor values. Results are virtually identical
gridd = build_grid(b0,bmax,I,grid_growth,bT_values,numel(inc.z),exact_anchors);

% Create output and figure folders if they do not exist yet
for is=1:numel(stil_values)
    stil_dir = fullfile(output_dir,sprintf('stil_%.4f',stil_values(is)));
    if ~isfolder(stil_dir)
        mkdir(stil_dir); 
    end
    if ~isfolder(fullfile(stil_dir,'steady_states'))
        mkdir(fullfile(stil_dir,'steady_states'));
    end
    if ~isfolder(fullfile(stil_dir,'transitions'))
        mkdir(fullfile(stil_dir,'transitions'));
    end
end
common_ss_dir = fullfile(output_dir,'steady_states');
if ~isfolder(common_ss_dir), mkdir(common_ss_dir); end

%% Parallel pool

if USE_PARALLEL
    if isempty(ver('parallel'))
        error('USE_PARALLEL=true requires the Parallel Computing Toolbox.')
    end
    if isempty(gcp('nocreate'))
        if isempty(NUM_WORKERS)
            parpool;
        else
            parpool(NUM_WORKERS);
        end
    end
end

%% Initial steady state

initial_file = fullfile(common_ss_dir,sprintf('SS_initial_b0_%.3f.mat',b0));

if RESUME && isfile(initial_file)
    L    = load(initial_file,'Res');
    Res0 = L.Res;
else
    fprintf('\nComputing the initial steady state...\n')
    Res0 = solve_steady_state(gridd,inc,par,num,b0,0,"GE",[],[],[],true);
    Res  = Res0;
    save(initial_file,'Res');
    clear Res
end

%% List all terminal steady-state and transition jobs

nB        = numel(bT_values);    % All debt limitd
nS        = numel(stil_values);  % \tilde{S} values
nM        = numel(modes);        % GE and PE
nJobs     = nB*nS*nM;            % Total jobs
job_bT    = zeros(nJobs,1);
job_stil  = zeros(nJobs,1);
job_mode  = strings(nJobs,1);
ss_files  = strings(nJobs,1);
tr_files  = strings(nJobs,1);
j         = 0;
for is=1:nS
    stil     = stil_values(is);
    stil_dir = fullfile(output_dir,sprintf('stil_%.4f',stil));
    for ib=1:nB
        bT = bT_values(ib);
        for im=1:nM
            j           = j+1;
            mode        = modes(im);
            job_bT(j)   = bT;
            job_stil(j) = stil;
            job_mode(j) = mode;
            ss_files(j) = fullfile(stil_dir,'steady_states',sprintf('SS_%s_bT_%.3f_stil_%.4f.mat',char(mode),bT,stil));
            tr_files(j) = fullfile(stil_dir,'transitions'  ,sprintf('TR_%s_bT_%.3f_stil_%.4f_T%i_perds%i.mat',char(mode),bT,stil,T,perds));
        end
    end
end

%% Terminal steady states

fprintf('\nTerminal steady states: %d jobs\n',nJobs)

if USE_PARALLEL
    parfor j=1:nJobs
        ssfile = char(ss_files(j));
        if ~(RESUME && isfile(ssfile))
            mode = job_mode(j);
            if mode=="PE"
                Res = solve_steady_state(gridd,inc,par,num,job_bT(j),job_stil(j),mode,Res0.r,Res0.r,Res0.wage,false);
            else
                Res = solve_steady_state(gridd,inc,par,num,job_bT(j),job_stil(j),mode,Res0.r,[],[],false);
            end
            Ssave = struct('Res',Res);
            save(ssfile,'-fromstruct',Ssave);
        end
    end
else
    for j=1:nJobs
        ssfile = char(ss_files(j));
        if ~(RESUME && isfile(ssfile))
            mode = job_mode(j);
            fprintf('SS %s, bT=% .3f, stil=%g\n',char(mode),job_bT(j),job_stil(j))
            if mode=="PE"
                Res = solve_steady_state(gridd,inc,par,num,job_bT(j),job_stil(j),mode,Res0.r,Res0.r,Res0.wage,true);
            else
                Res = solve_steady_state(gridd,inc,par,num,job_bT(j),job_stil(j),mode,Res0.r,[],[],true);
            end
            Ssave = struct('Res',Res);
            save(ssfile,'-fromstruct',Ssave);
        end
    end
end

fprintf('Terminal steady states completed.\n')

%% Transitions

fprintf('\nTransitions: %d jobs\n',nJobs)

if USE_PARALLEL
    parfor j=1:nJobs
        trfile = char(tr_files(j));
        if ~(RESUME && isfile(trfile))
            L                 = load(char(ss_files(j)),'Res');
            ResT              = L.Res;
            keep_distribution = job_mode(j)=="GE" && ...
                                abs(job_bT(j)-benchmark_bT)<1e-12 && ...
                                abs(job_stil(j)-stil_values(1))<1e-12;
            R                 = solve_transition(Res0,ResT,Time,eval_times,num,job_mode(j),keep_distribution,false);
            Ssave             = struct('R',R);
            save(trfile,'-fromstruct',Ssave);
        end
    end
else
    for j=1:nJobs
        trfile = char(tr_files(j));
        if ~(RESUME && isfile(trfile))
            fprintf('TR %s, bT=% .3f, stil=%g\n',char(job_mode(j)),job_bT(j),job_stil(j))
            L                 = load(char(ss_files(j)),'Res');
            ResT              = L.Res;
            keep_distribution = job_mode(j)=="GE" && ...
                                abs(job_bT(j)-benchmark_bT)<1e-12 && ...
                                abs(job_stil(j)-stil_values(1))<1e-12;
            R                 = solve_transition(Res0,ResT,Time,eval_times,num,job_mode(j),keep_distribution,true);
            Ssave             = struct('R',R);
            save(trfile,'-fromstruct',Ssave);
        end
    end
end

fprintf('Transitions completed.\n')

%% Gather the separately saved transition files into one smaller summary file for each \tilde{S}

summary_files = strings(nS,1);   % For each \tilde{S}

for is=1:nS % For each \tilde{S}
    stil                       = stil_values(is);
    stil_dir                   = fullfile(output_dir,sprintf('stil_%.4f',stil));
    Results.b0                 = b0;
    Results.bT_values          = bT_values(:);
    Results.severity           = (bT_values(:)-b0)./abs(b0);
    Results.stil               = stil;
    Results.modes              = modes;
    Results.grid_specs         = struct('name',Tgrid,'max_time',T);
    Results.eval_times         = eval_times(:);
    Results.CEG                = nan(nB,nM,1);
    Results.massratio_terminal = nan(nB,nM,1);
    Results.massratio_at_eval  = nan(nB,nM,1,numel(eval_times));
    Results.conv               = nan(nB,nM,1);
    Results.terminal_K_gap     = nan(nB,nM,1);
    Results.initial_file       = string(initial_file);
    Results.terminal_files     = strings(nB,nM);
    Results.transition_files   = strings(nB,nM,1);
    Results.gridd              = gridd;

    for ib=1:nB % For each debt limit
        bT = bT_values(ib);
        for im=1:nM % GE and PE
            mode                                 = modes(im);
            ssfile                               = fullfile(stil_dir,'steady_states',sprintf('SS_%s_bT_%.3f_stil_%.4f.mat',char(mode),bT,stil));
            trfile                               = fullfile(stil_dir,'transitions',sprintf('TR_%s_bT_%.3f_stil_%.4f_T%i_perds%i.mat',char(mode),bT,stil,T,perds));
            L                                    = load(trfile,'R');
            R                                    = L.R;
            Results.CEG(ib,im,1)                 = R.CEG;
            Results.massratio_terminal(ib,im,1)  = R.massratio_terminal;
            Results.massratio_at_eval(ib,im,1,:) = reshape(R.massratio_at_eval,1,1,1,[]);
            Results.conv(ib,im,1)                = R.conv;
            Results.terminal_K_gap(ib,im,1)      = R.terminal_K_gap;
            Results.terminal_files(ib,im)        = string(ssfile);
            Results.transition_files(ib,im,1)    = string(trfile);
        end
    end

    summary_files(is) = fullfile(stil_dir,'PEGE_grid_results.mat');
    save(char(summary_files(is)),'Results');
    clear Results
end

%% Figure 1
Plot = plot_main_v2(summary_files,figure_dir,FIG_VISIBLE,T,perds,eval_times);

fprintf('\nDone \n')
fprintf('Results: %s\n',output_dir)
fprintf('Figure:  %s\n',figure_dir)
