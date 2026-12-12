%% Replication of the online appendix
% All calibration and numerical settings are collected in this script, and are the same as in
% the paper (run_all.m in the paper's replication code). Settings specific to one section are
% at the top of that section's script (section1_paths.m, ...)
%
% The code first computes the initial steady state and the terminal steady states that the
% chosen sections need, then runs each section. If USE_PARALLEL=true, the terminal steady states
% and the transitions are solved with parfor

clear
close all
clc

REPO_ROOT    = fileparts(mfilename('fullpath'));
addpath(fullfile(REPO_ROOT,'src'));
addpath(fullfile(REPO_ROOT,'src','regimes'));       % credit regimes (Section 7.2)

%% Settings

% Sections of the online appendix to run
SECTIONS     = [1 2 3 4 5 6 7.1 7.2];             % e.g. 1 or [1 2 3]

% Parallel or serial run
USE_PARALLEL = true;                              % false runs ordinary FOR loops
NUM_WORKERS  = [];                                % [] lets MATLAB choose
RESUME       = true;                              % reuse existing MAT files
FIG_VISIBLE  = 'off';                             % 'on' to see the figures
% Debt limits
b0           = -1;                                 % Initial debt limit
chi_grid     = [(0.1:0.1:1.2), (1.25:0.025:1.4)];  % Terminal limits inserted in the wealth grid, as in the paper
stil         = 0.0001;                             % \tilde{S}, benchmark

% Wealth grid
I             = 401;                               % Grid points
bmax          = 100;                               % Upper bound
grid_growth   = 0.01;                              % Step size growth rate
exact_anchors = 1;                                 % If = 1, the grid hits the terminal limits exactly

% Benchmark time grid: coarse grid with long tail
T             = 2000;                              % End period
eval_times    = [25 100];                          % Snapshots of CDF
tg            = 0.025;
perds0        = 321;
Tbase         = [0;0.001 + (T-0.001).*(((1+tg).^(1:perds0)'-1)/((1+tg).^perds0-1));eval_times(:)];
Tbase         = unique(sort(Tbase));
Tbase         = Tbase(Tbase>=0 & Tbase<=T);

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
num.accel            = 'anderson';              % Anderson acceleration of the GE capital-path iteration
num.aa_m             = 5;                       % Anderson memory
num.aa_beta          = 0.5;                     % Anderson mixing

%% Folders

output_dir    = fullfile(REPO_ROOT,'output');
figure_dir    = fullfile(REPO_ROOT,'figures');
ss_dir        = fullfile(output_dir,'steady_states');
for d = {output_dir,figure_dir,ss_dir}
    if ~isfolder(d{1})
        mkdir(d{1});
    end
end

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
    NW = gcp().NumWorkers;
else
    NW = 0;                                     % parfor (k=1:n,0) runs as an ordinary loop
end

%% Wealth grid and initial steady state

bT_grid      = b0 + chi_grid.*abs(b0);
gridd        = build_grid(b0,bmax,I,grid_growth,bT_grid,numel(inc.z),exact_anchors);
initial_file = fullfile(ss_dir,sprintf('SS_initial_b0_%.3f.mat',b0));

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

%% Terminal steady states needed by the chosen sections

% Rows: terminal limit, \tilde{S}, and 1 if the fixed-price (PE) steady state is also needed
% The terminal limits must be exact nodes of the wealth grid: use the values in bT_grid, which the grid is built to contain
ss_list = zeros(0,3);
if any(SECTIONS==1)
    ss_list = [ss_list; -0.5 stil 1; 0 stil 1];
end
if any(SECTIONS==2) || any(SECTIONS==3) || any(SECTIONS==6)
    ss_list = [ss_list; -0.5 stil 0];
end
if any(SECTIONS==4)
    chi4    = [0.3 0.5 0.7 0.8 0.9 1.0 1.1 1.2];                % contraction sizes in Section 4
    bT4     = arrayfun(@(c) bT_grid(abs(chi_grid-c)<1e-9),chi4);
    ss_list = [ss_list; bT4(:) stil*ones(numel(bT4),1) zeros(numel(bT4),1)];
end
if any(SECTIONS==5)
    stil5   = 0.0005;                                            % Section 5 also checks this \tilde{S} with its own terminal steady state
    ss_list = [ss_list; -0.5 stil 0; -0.5 stil5 0];
end
ss_list = sortrows(ss_list,-3);                                  % keep the PE flag if a limit is listed twice
[~,iu]  = unique(ss_list(:,1:2),'rows','stable');
ss_list = ss_list(iu,:);

% One job per steady state: GE for every row, PE for the rows that need it
ss_name  = @(mode,bT,st) fullfile(ss_dir,sprintf('SS_%s_bT_%.3f_stil_%.4f.mat',mode,bT,st));
isPE     = ss_list(:,3)==1;
job_bT   = [ss_list(:,1); ss_list(isPE,1)];
job_stil = [ss_list(:,2); ss_list(isPE,2)];
job_mode = [repmat("GE",size(ss_list,1),1); repmat("PE",sum(isPE),1)];
nJobs    = numel(job_bT);
ss_files = strings(nJobs,1);
for j=1:nJobs
    ss_files(j) = ss_name(char(job_mode(j)),job_bT(j),job_stil(j));
end
todo     = find(~(RESUME & isfile(ss_files)));

% The steady states are solved on the parallel workers, which use one computational thread each.
% Solved in the main MATLAB session instead, they would differ in the last digits
fprintf('\nTerminal steady states: %d to compute\n',numel(todo))
parfor (jj=1:numel(todo),NW)
    j    = todo(jj);
    mode = job_mode(j);
    if mode=="PE"
        Res = solve_steady_state(gridd,inc,par,num,job_bT(j),job_stil(j),mode,Res0.r,Res0.r,Res0.wage,false);
    else
        Res = solve_steady_state(gridd,inc,par,num,job_bT(j),job_stil(j),mode,Res0.r,[],[],false);
    end
    Ssave = struct('Res',Res);
    save(char(ss_files(j)),'-fromstruct',Ssave);
end

%% Sections

if any(SECTIONS==1)
    section1_paths
end
if any(SECTIONS==2)
    section2_search                             % needs the output of Section 1
end
if any(SECTIONS==3)
    section3_deadline                           % needs the output of Section 1
end
if any(SECTIONS==4)
    section4_sizes
end
if any(SECTIONS==5)
    section5_drift                              % needs the output of Section 1
end
if any(SECTIONS==6)
    section6_derivative                         % needs the output of Sections 1 and 2
end
if any(SECTIONS==7.1)
    section7_1_wage
end
if any(SECTIONS==7.2)
    section7_2_regimes                          % runs in the main MATLAB session
end

fprintf('\nDone \n')
fprintf('Results: %s\n',output_dir)
fprintf('Figures: %s\n',figure_dir)
