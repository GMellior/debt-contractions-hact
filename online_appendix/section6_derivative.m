%% Online Appendix Section 6: the welfare derivative with respect to the path (chi = 0.5)
% Called from run_appendix.m, after Sections 1 and 2 (it uses the best date a* and the directional
% checks of Section 2, and the best path of Section 1 as a warm start)
%
% At the best one-step tightening a*, on the time grid of the directional checks in Section 2, the
% welfare change from delaying the contraction is split into a direct effect, at the baseline path
% of prices, and a price effect
% (1) General-equilibrium transitions: the one-step tightening at a*, a*-eps0 and a*+eps0
% (2) The same three paths, and the delays of grid points k..M by eps0 (k = 2..M), at the baseline
%     path of prices: the direct effect
% (3) Delay of the whole contraction: the price effect is the general-equilibrium change minus the
%     direct effect. Check: the price term of Step 4, int e^{-rho t} Xi_t dK_t dt, with dK_t from (1)
% (4) Delays of grid points k..M: the price effect is the general-equilibrium change (Section 2)
%     minus the direct effect
% (5) The sign of Xi_t along the baseline transition

%% Settings

s6.bT        = -0.5;                                  % chi = 0.5
s6.tol       = 1e-8;                                  % GE tolerance on the capital path
s6.eps0      = 0.25;                                  % Date change (years), as in Section 2
s6.eps_check = 0.5;                                   % The time grid also contains a*+eps_check, as in Section 2

s6_dir       = fullfile(output_dir,'section6');
if ~isfolder(s6_dir)
    mkdir(s6_dir);
end
s1_search    = fullfile(output_dir,'section1',sprintf('S1_search_bT_%.2f.mat',s6.bT));
s2_kkt       = fullfile(output_dir,'section2','S2_kkt.mat');
if ~isfile(s1_search) || ~isfile(s2_kkt)
    error('Section 6 uses the results of Sections 1 and 2: run them first.')
end
L            = load(s1_search,'O');
O1           = L.O;                                   % best path in the family (Section 1)
L            = load(s2_kkt,'KKT');
KKT          = L.KKT;                                 % directional checks at a* (Section 2)
L            = load(ss_name('GE',s6.bT,stil),'Res');
ResT         = L.Res;
bgrid        = Res0.gridd.b(:);
bT           = s6.bT;
M            = KKT.M;                                 % grid points in [b0,bT)
astar        = KKT.astar;
eps0         = s6.eps0;
Kfr          = @(r) inc.avgZ*((r+par.delta)/(par.alpha*par.Aprod)).^(1/(par.alpha-1));   % capital implied by r

num6                = num;                            % tighter GE tolerance for this section
num6.transition_tol = s6.tol;

%% (1) and (2) Transitions

deriv_file = fullfile(s6_dir,'S6_derivative.mat');

if RESUME && isfile(deriv_file)
    L  = load(deriv_file,'D6');
    D6 = L.D6;
else
    fprintf('\nSection 6: welfare derivative at a* = %.3f\n',astar)
    Tc    = unique(sort([Tbase; astar-eps0; astar; astar+eps0; astar+s6.eps_check]));
    tm    = 0.5*(Tc(1:end-1)+Tc(2:end));
    Kinit = interp1(O1.Time,O1.K_t,Tc,'linear','extrap');
    jump  = @(a) b0 + (bT-b0)*(tm>a);

    % (1) General equilibrium: one-step tightening at a*, a*-eps0 and a*+eps0
    aa = [astar astar-eps0 astar+eps0];
    G  = cell(3,1);
    parfor (q=1:3,NW)
        R    = solve_transition_path(Res0,ResT,Tc,jump(aa(q)),num6,"GE",false,[],Kinit);
        G{q} = struct('CEG',R.CEG,'conv',R.conv,'r_t',R.r_t,'w_t',R.w_t,'Xi_t',R.Xi_t,'W0',R.W0,'W1',R.W1);
    end
    G = [G{:}];

    % (2) Baseline prices: the same three paths, then the delays of grid points k..M by eps0
    numF        = num6;
    numF.r_path = G(1).r_t;
    numF.w_path = G(1).w_t;
    bp          = [jump(astar) jump(astar-eps0) jump(astar+eps0) zeros(numel(tm),M-1)];
    for k=2:M
        bk                = b0*ones(size(tm));
        bk(tm>astar)      = 0.5*(bgrid(k-1)+bgrid(k));    % grid points 1..k-1 switched on, k not
        bk(tm>astar+eps0) = bT;
        bp(:,k+2)         = bk;
    end
    nF = size(bp,2);
    CF = nan(nF,1);
    parfor (q=1:nF,NW)
        R     = solve_transition_path(Res0,ResT,Tc,bp(:,q),numF,"FIX",false,[],[]);
        CF(q) = R.CEG;
    end

    D6.astar   = astar;
    D6.eps0    = eps0;
    D6.M       = M;
    D6.b       = bgrid(1:M);
    D6.Time    = Tc;
    D6.G       = G;                                   % 1: a*, 2: a*-eps0, 3: a*+eps0
    D6.CEG_fix = CF;                                  % 1-3: as G; 3+(k-1): delay of grid points k..M
    save(deriv_file,'D6');
end

%% (3) to (5) Direct and price effects

G      = D6.G;
dt     = diff(D6.Time);
disc   = [1; cumprod(1./(1+par.rho*dt(1:end-1)))];
wgt    = disc.*dt./(1+par.rho*dt);                                         % discounted length of each time interval
dCEGdW = 100/(1-par.sigma)*(G(1).W1/G(1).W0)^(1/(1-par.sigma))/G(1).W1;    % CEG (pp) per unit of welfare

% (3) Delay of the whole contraction (central differences)
sh_ge  = (G(3).CEG-G(2).CEG)/(2*D6.eps0);
sh_dir = (D6.CEG_fix(3)-D6.CEG_fix(2))/(2*D6.eps0);
sh_pr  = sh_ge-sh_dir;
sh_xi  = dCEGdW*sum(wgt.*G(1).Xi_t.*(Kfr(G(3).r_t)-Kfr(G(2).r_t)))/(2*D6.eps0);

% (4) Delays of grid points k..M, k = 2..M
dk_dir = (D6.CEG_fix(4:end)-D6.CEG_fix(1))/D6.eps0;
dk_ge  = KKT.d(2:D6.M);
dk_pr  = dk_ge-dk_dir;

% (5) Xi_t, in CEG (pp) per unit of capital per year
xi     = dCEGdW*G(1).Xi_t;

fid = fopen(fullfile(s6_dir,'section6_results.txt'),'w');
for fo = [1 fid]
    fprintf(fo,'\nWelfare derivative at a* = %.3f, chi = 0.5 (time grid of Section 2, %d points; largest GE conv %.1e)\n', ...
            D6.astar,numel(D6.Time),max([G.conv]));
    fprintf(fo,'Delay of the whole contraction (central difference, %.2f years), pp per year\n',D6.eps0);
    fprintf(fo,'  general equilibrium            %+.5f   (Section 2: %+.5f)\n',sh_ge,KKT.grad_shift);
    fprintf(fo,'  direct effect                  %+.5f\n',sh_dir);
    fprintf(fo,'  price effect                   %+.5f\n',sh_pr);
    fprintf(fo,'  price term from Xi_t           %+.5f\n',sh_xi);
    fprintf(fo,'Delays of grid points k..M by %.2f years (k = 2..%d), pp per year\n',D6.eps0,D6.M);
    fprintf(fo,'  general equilibrium (Section 2) between %+.5f and %+.5f; negative for %d of %d\n',min(dk_ge),max(dk_ge),sum(dk_ge<0),D6.M-1);
    fprintf(fo,'  direct effect between %+.5f and %+.5f; negative for %d of %d\n',min(dk_dir),max(dk_dir),sum(dk_dir<0),D6.M-1);
    fprintf(fo,'  price effect between %+.5f and %+.5f\n',min(dk_pr),max(dk_pr));
    fprintf(fo,'Xi_t along the baseline transition: positive on %d of %d time intervals; between %.2f and %.2f pp per unit of capital per year\n', ...
            sum(xi>0),numel(xi),min(xi),max(xi));
end
fclose(fid);
