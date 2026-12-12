%% Online Appendix Section 6: a wage-indexed limit under an aggregate productivity shock
% Called from run_appendix.m
%
% The limit is indexed to the wage, b_t = -(w_t/w0)^eta, so that it equals -1 in the initial steady
% state. TFP rises unexpectedly and returns, A_t = A(1+eps*exp(-etaA*t)). The comparison is the same
% shock with the limit fixed at -1. Legacy debt drifts up at least at \tilde{S} = 0.0001
%
% (1) Initial steady state on the wealth grid extended down to bext, with the spacing it has at -1,
%     and the extended state constraints below -1. It is solved in the main MATLAB session, as in
%     the original code
% (2) For each shock, the transition with the limit fixed at -1, then the indexed limit. The dates
%     at which the limit crosses each grid point are solved for jointly with the transition: given
%     the crossing dates, they are added to the time grid and the transition is solved with the
%     paper's scheme; the equilibrium wage gives new crossing dates; the update is damped and the
%     two steps are repeated until the dates change by less than tol_tau (Table 6, Figure 3)

%% Settings for this section

s6.eps      = [0.02 0.05];                          % Size of the TFP shock
s6.etaA     = 0.25;                                 % Rate at which TFP returns
s6.eta_w    = 8;                                    % Elasticity of the limit to the wage
s6.bext     = -1.6;                                 % Lowest point of the extended wealth grid
s6.dl       = 1e-3;                                 % A grid point is below the limit if the limit exceeds it by more than dl
s6.damp     = 0.5;                                  % Damping of the crossing-date update
s6.tol_tau  = 1e-4;                                 % Stop when the crossing dates change by less than this (years)
s6.maxit    = 60;                                   % Largest number of crossing-date iterations
s6.tol      = 1e-8;                                 % GE tolerance on the capital path
s6.dt_fine  = 0.05;                                 % Time step of the fine time grid (years)...
s6.T_fine   = 50;                                   % ... up to this date
s6.fig_eps  = 0.05;                                 % Shock shown in the figure
s6.fig_T    = 40;                                   % Years shown in the figure

s6_dir      = fullfile(output_dir,'section6');
if ~isfolder(s6_dir)
    mkdir(s6_dir);
end

num6                = num;                          % tighter GE tolerance for this section
num6.transition_tol = s6.tol;

%% (1) Initial steady state on the extended grid

ext_file = fullfile(ss_dir,sprintf('SS_initial_b0_%.3f_extended_%.3f.mat',b0,s6.bext));

if RESUME && isfile(ext_file)
    L    = load(ext_file,'Res');
    ResE = L.Res;
else
    gE   = extend_grid(Res0.gridd,s6.bext);
    t0   = tic;
    ResE = solve_steady_state(gE,inc,par,num,b0,stil,"GE",Res0.r,[],[],false);
    Res  = ResE;
    save(ext_file,'Res');
    clear Res
    fprintf('\nSection 6: extended grid, I=%d, bmin=%.3f; SS r=%.6f (original grid %.6f), K=%.5f (%.5f), mass below -1: %.1e (%.0f s)\n', ...
            ResE.gridd.I,ResE.gridd.b(1),ResE.r,Res0.r,ResE.K,Res0.K, ...
            sum(ResE.dens(ResE.gridd.b<-1-1e-12,:).*ResE.gridd.baydelta(ResE.gridd.b<-1-1e-12,:),'all'),toc(t0))
end

%% (2) Transitions with the limit fixed at -1 and indexed to the wage

wage_file = fullfile(s6_dir,'S6_wage.mat');

if RESUME && isfile(wage_file)
    L  = load(wage_file,'W6');
    W6 = L.W6;
else
    fprintf('\nSection 6: wage-indexed limit, %d shocks\n',numel(s6.eps))

    % Benchmark time grid plus steps of dt_fine up to T_fine
    Tb6 = unique(sort([Tbase(:); (0:s6.dt_fine:s6.T_fine)']));
    Tb6 = Tb6([true; diff(Tb6)>1e-9]);

    nE  = numel(s6.eps);
    out = cell(nE,1);
    parfor (q=1:nE,NW)
        ep           = s6.eps(q);
        w0           = ResE.wage;
        A0           = ResE.Aprod;
        bgr          = ResE.gridd.b(:);
        RT           = ResE;
        RT.stil      = stil;
        RT.inpvec(2) = -1;
        N            = numel(Tb6)-1;
        tm           = 0.5*(Tb6(1:end-1)+Tb6(2:end));

        % Limit fixed at -1
        numk        = num6;
        numk.A_path = A0*(1+ep*exp(-s6.etaA*tm));
        F           = solve_transition_path(ResE,RT,Tb6,-ones(N,1),numk,"GE",false,[],[]);

        % Indexed limit: iterate on the crossing dates, starting from the wage of the fixed limit
        ell   = -(F.w_t/w0).^s6.eta_w;
        tau   = crossing_dates(tm,ell,bgr,s6.dl);
        Kprev = F;
        hist  = zeros(0,4);
        d     = Inf;
        R     = F;
        for it=1:s6.maxit
            [Tg,bp]     = path_from_crossings(tau,Tb6,bgr);
            tmg         = 0.5*(Tg(1:end-1)+Tg(2:end));
            numk        = num6;
            numk.A_path = A0*(1+ep*exp(-s6.etaA*tmg));
            Kin         = interp1(Kprev.Time,Kprev.K_t,Tg,'linear','extrap');
            R           = solve_transition_path(ResE,RT,Tg,bp,numk,"GE",false,[],Kin);
            ell         = -(R.w_t/w0).^s6.eta_w;
            tauN        = crossing_dates(tmg,ell,bgr,s6.dl);

            % Largest change in the crossing dates (Inf if a grid point gains or loses a crossing)
            same = isequal(size(tauN),size(tau)) && isequal(isfinite(tauN),isfinite(tau));
            if same
                dd                 = abs(tauN-tau);
                dd(~isfinite(tau)) = 0;
                d                  = max(dd(:));
                if isempty(d)
                    d = 0;
                end
            else
                d = Inf;
            end
            hist(end+1,:) = [it d size(tauN,1) R.CEG];

            % Damped update
            if same && it>1
                tau                  = tau + s6.damp*(tauN-tau);
                tau(~isfinite(tauN)) = tauN(~isfinite(tauN));
            else
                tau = tauN;
            end
            Kprev = R;
            if d<s6.tol_tau
                break
            end
        end
        out{q} = struct('eps',ep,'F',F,'R',R,'hist',hist,'d',d,'w0',w0);
    end
    W6 = [out{:}];
    save(wage_file,'W6');
end

%% Results

zL  = ResE.incproc.z(1);
fid = fopen(fullfile(s6_dir,'section6_results.txt'),'w');
for fo = [1 fid]
    fprintf(fo,'\nPositive TFP shock A(1+eps exp(-%.2f t)); limit fixed at -1 or indexed b_t = -(w_t/w0)^%g; grid from %.1f; S~ = %g\n', ...
            s6.etaA,s6.eta_w,s6.bext,stil);
    for q=1:numel(W6)
        o   = W6(q);
        R   = o.R;
        F   = o.F;
        nat = -R.w_t*zL./R.r_t;                                  % natural limit of the lowest income state
        fprintf(fo,'--- eps = %.2f\n',o.eps);
        fprintf(fo,'   fixed limit: CEG %+.5f (conv %.1e, %d outer);  indexed: CEG %+.5f (conv %.1e), crossing-date iterations %d (last change %.1e years)\n', ...
                F.CEG,F.conv,F.outer,R.CEG,R.conv,size(o.hist,1),o.d);
        fprintf(fo,'      wage at impact %+.2f%%, loosest limit %.4f, max legacy mass (debt below -1) %.4f, max mass below the operative limit %.4f\n', ...
                100*(R.w_t(1)/o.w0-1),min(R.b_path),max(R.legacy_mass),max(R.mass_L_t(2:end)));
        fprintf(fo,'      min distance to natural limit %.3f; min resources at the loosest limit, z_L %.4f\n', ...
                min(R.b_path-nat),min(R.w_t*zL+R.r_t*min(R.b_path)));
        fprintf(fo,'      CEG by income state: indexed %s, fixed %s\n',mat2str(R.CEG_z',4),mat2str(F.CEG_z',4));
    end

    % Table 6
    fprintf(fo,'\nTable 6: wage-indexed versus fixed limit, positive TFP shock\n');
    fprintf(fo,'  %-52s%s\n','',sprintf('   eps = %.2f',[W6.eps]));
    rowf = @(name,fmt,v) fprintf(fo,'  %-52s%s\n',name,sprintf(fmt,v));
    rowf('Wage at impact (% deviation)','%12.2f',arrayfun(@(o) 100*(o.R.w_t(1)/o.w0-1),W6));
    rowf('Loosest indexed limit','%12.3f',arrayfun(@(o) min(o.R.b_path),W6));
    rowf('Largest mass with debt below -1','%12.2f',arrayfun(@(o) max(o.R.legacy_mass),W6));
    rowf('Crossing-date iterations','%12d',arrayfun(@(o) size(o.hist,1),W6));
    rowf('Smallest distance to the natural limit','%12.2f',arrayfun(@(o) min(o.R.b_path+o.R.w_t*zL./o.R.r_t),W6));
    rowf('Smallest resources at the loosest limit, low income','%12.3f',arrayfun(@(o) min(o.R.w_t*zL+o.R.r_t*min(o.R.b_path)),W6));
    rowf('CEG, fixed limit','%+12.3f',arrayfun(@(o) o.F.CEG,W6));
    rowf('CEG, wage-indexed limit','%+12.3f',arrayfun(@(o) o.R.CEG,W6));
    zn = {'low','middle','high'};
    for iz=1:3
        v = arrayfun(@(o) sprintf('   %+.3f vs %+.3f',o.R.CEG_z(iz),o.F.CEG_z(iz)),W6,'UniformOutput',false);
        fprintf(fo,'  %-52s%s\n',sprintf('  %s income (indexed vs fixed)',zn{iz}),[v{:}]);
    end
    fprintf(fo,'  Fixed-limit transitions: %s iterations of the capital path\n',mat2str(arrayfun(@(o) o.F.outer,W6)));

    % Numbers in the text, for the shock in the figure
    o    = W6(abs([W6.eps]-s6.fig_eps)<1e-12);
    R    = o.R;
    F    = o.F;
    tmR  = 0.5*(R.Time(1:end-1)+R.Time(2:end));
    tmF  = 0.5*(F.Time(1:end-1)+F.Time(2:end));
    dKR  = 100*(R.K_t/R.K_t(1)-1);
    dKF  = 100*(F.K_t/F.K_t(1)-1);
    dCR  = 100*(R.C_t/R.C_t(end)-1);
    dCF  = 100*(F.C_t/F.C_t(end)-1);
    ell  = -(R.w_t/o.w0).^s6.eta_w;
    [~,iKmin] = min(dKR);
    [~,iwmin] = min(R.w_t);
    [~,ilmax] = max(ell);
    [~,ibmax] = max(R.b_path);
    i_leg     = find(R.mass_L_t>1e-3,1);
    fprintf(fo,'\nText, eps = %.2f\n',o.eps);
    fprintf(fo,'  Mass with debt below -1: %.3f after 1 year, %.3f after 2 years\n', ...
            interp1(R.Time,R.legacy_mass,1),interp1(R.Time,R.legacy_mass,2));
    fprintf(fo,'  Mass below the operative limit first exceeds 0.001 at t = %.2f years\n',tmR(i_leg));
    fprintf(fo,'  Largest rise in aggregate consumption: fixed %+.3f%%, indexed %+.3f%%\n',max(dCF),max(dCR));
    fprintf(fo,'  Largest rise in capital: fixed %+.3f%% (t = %.2f), indexed %+.3f%% (t = %.2f); ratio %.2f\n', ...
            max(dKF),F.Time(find(dKF==max(dKF),1)),max(dKR),R.Time(find(dKR==max(dKR),1)),max(dKR)/max(dKF));
    fprintf(fo,'  Lowest capital, indexed: %+.3f%% at t = %.1f years\n',dKR(iKmin),R.Time(iKmin));
    fprintf(fo,'  Lowest wage, indexed: %+.3f%% at t = %.1f years\n',100*(R.w_t(iwmin)/o.w0-1),tmR(iwmin));
    fprintf(fo,'  Tightest limit: -(w_t/w0)^%g = %.4f at t = %.1f years; on the grid %.4f at t = %.1f years\n', ...
            s6.eta_w,ell(ilmax),tmR(ilmax),R.b_path(ibmax),tmR(ibmax));
    fprintf(fo,'  At t = %.0f: capital %+.1e%%, wage %+.1e%%, mass below -1 %.1e (fixed limit: capital %+.1e%%)\n', ...
            R.Time(end),dKR(end),100*(R.w_t(end)/o.w0-1),R.legacy_mass(end),dKF(end));
end
fclose(fid);

%% Figure 3

plot_fig_wage_pos(W6(abs([W6.eps]-s6.fig_eps)<1e-12),s6.eta_w,s6.fig_T,figure_dir,FIG_VISIBLE);
