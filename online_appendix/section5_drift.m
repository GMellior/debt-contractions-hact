%% Online Appendix Section 5: minimum drift for legacy debt (chi = 0.5)
% Called from run_appendix.m, after Section 1 (its best path warm-starts the transitions)
%
% Transition welfare as a function of the minimum drift \tilde{S} of legacy debt, for the immediate
% contraction and the one-step tightening announced at t=0 and implemented at year 8.2 (Table 5).
% \tilde{S} applies during the transition. The terminal value function is that of the steady state
% with \tilde{S} = 0.0001 (it only enters through the value below bT at T=2000). One row checks
% \tilde{S} = 0.0005 with its own terminal steady state

%% Settings for this section

s5.bT       = -0.5;                                                     % chi = 0.5
s5.stil     = [0 2.5e-5 5e-5 1e-4 2e-4 5e-4 1e-3 2e-3 5e-3 1e-2 2e-2 5e-2];  % Minimum drift \tilde{S} during the transition
s5.a        = [0 8.2];                                                  % Implementation dates: immediate, one-step at 8.2
s5.stil_own = stil5;                                                    % Checked with its own terminal steady state (run_appendix.m)
s5.tol      = 1e-8;                                                     % GE tolerance on the capital path
s5.eps0     = 0.25;                                                     % The time grid also contains 8.2 +/- eps0, as in Section 2

s5_dir      = fullfile(output_dir,'section5');
if ~isfolder(s5_dir)
    mkdir(s5_dir);
end
s1_search   = fullfile(output_dir,'section1',sprintf('S1_search_bT_%.2f.mat',s5.bT));
if ~isfile(s1_search)
    error('Section 5 uses the best path of Section 1 as a warm start: run Section 1 first.')
end
L           = load(s1_search,'O');
O1          = L.O;                                                      % best path in the family (Section 1)
L           = load(ss_name('GE',s5.bT,stil),'Res');
RT1         = L.Res;                                                    % terminal steady state, \tilde{S} = 0.0001
L           = load(ss_name('GE',s5.bT,s5.stil_own),'Res');
RT5         = L.Res;                                                    % terminal steady state, \tilde{S} = 0.0005
bgrid       = Res0.gridd.b(:);
bT          = s5.bT;
M           = find(bgrid<bT-1e-12,1,'last');                            % grid points in [b0,bT)

num5                = num;                                              % tighter GE tolerance for this section
num5.transition_tol = s5.tol;

%% Transitions

drift_file = fullfile(s5_dir,'S5_drift.mat');

if RESUME && isfile(drift_file)
    L  = load(drift_file,'D5');
    D5 = L.D5;
else
    fprintf('\nSection 5: transition welfare by minimum drift\n')

    % One time grid for all transitions: the benchmark grid plus 8.2 and 8.2 +/- eps0
    t    = 8.2*ones(M,1);
    p    = [t; t+s5.eps0; t-s5.eps0];
    p    = p(p>=0 & p<=Tbase(end));
    Tg   = unique(sort([Tbase(:); p]));
    Tg   = Tg([true; diff(Tg)>1e-9]);
    Kin  = interp1(O1.Time,O1.K_t,Tg,'linear','extrap');

    % Jobs: every (\tilde{S}, date) pair, then the check with its own terminal steady state
    nS      = numel(s5.stil);
    nA      = numel(s5.a);
    job_s   = [kron(s5.stil(:),ones(nA,1)); s5.stil_own*ones(nA,1)];
    job_a   = [repmat(s5.a(:),nS,1); s5.a(:)];
    job_own = [false(nS*nA,1); true(nA,1)];
    nJ      = numel(job_s);
    W       = zeros(nJ,1);
    cv      = zeros(nJ,1);
    parfor (q=1:nJ,NW)
        if job_own(q)
            RT      = RT5;
        else
            RT      = RT1;
            RT.stil = job_s(q);
        end
        bp    = path_from_dates(job_a(q)*ones(M,1),Tg,bgrid,M,b0,bT);
        R     = solve_transition_path(Res0,RT,Tg,bp,num5,"GE",false,[],Kin);
        W(q)  = R.CEG;
        cv(q) = R.conv;
    end

    D5 = struct('stil',s5.stil(:),'a',s5.a(:)','N',numel(Tg), ...
                'W',reshape(W(1:nS*nA),nA,nS)','conv',reshape(cv(1:nS*nA),nA,nS)', ...
                'stil_own',s5.stil_own,'W_own',W(nS*nA+1:end)','conv_own',cv(nS*nA+1:end)');
    save(drift_file,'D5');
end

%% Results

i_own = find(abs(D5.stil-D5.stil_own)<1e-12);
fid   = fopen(fullfile(s5_dir,'section5_results.txt'),'w');
for fo = [1 fid]
    fprintf(fo,'\nTransition CEG by minimum drift, chi = 0.5 (GE, %d time points, largest conv %.0e)\n',D5.N,max([D5.conv(:); D5.conv_own(:)]));
    fprintf(fo,'The terminal value is that of the steady state with S~ = %g\n',stil);
    fprintf(fo,'  %-9s  %10s  %15s\n','S~','immediate','one-step at 8.2');
    for i=1:numel(D5.stil)
        fprintf(fo,'  %-9g  %10.5f  %15.5f\n',D5.stil(i),D5.W(i,1),D5.W(i,2));
    end
    fprintf(fo,'  Check, S~ = %g with its own terminal steady state: %.5f  %.5f (differences from the scan %+.1e, %+.1e)\n', ...
            D5.stil_own,D5.W_own,D5.W_own-D5.W(i_own,:));
    fprintf(fo,'  Welfare falls as S~ rises: immediate %d, one-step at 8.2 %d\n',all(diff(D5.W(:,1))<0),all(diff(D5.W(:,2))<0));
    fprintf(fo,'\nTable 5: transition welfare by minimum drift (rounded as in the appendix)\n');
    for i=1:numel(D5.stil)
        fprintf(fo,'  %-9g  %8.3f  %8.3f\n',D5.stil(i),D5.W(i,1),D5.W(i,2));
    end
end
fclose(fid);
