function Out = plot_main_v2(summary_files,figure_dir,fig_visible,Tfinal,perds,eval_times)
% Create and export Figure 1
%
% summary_files(1): output/stil_0.0001/PEGE_grid_results.mat
% summary_files(2): output/stil_0.0005/PEGE_grid_results.mat
%
% Example:
%   Plot = plot_main_figure(summary_files,figure_dir,FIG_VISIBLE,2000,perds);

benchmarkBT    = -0.5;
snapshotTimes  = [0,eval_times];
fontSize       = 13;
legFS          = 13;
summary_files  = string(summary_files);
baseDir        = fileparts(summary_files(1));
outputDir      = fileparts(baseDir);

%% Load the two summary files
S              = load(summary_files(1),'Results');
ResultsBase    = S.Results;
S              = load(summary_files(2),'Results');
ResultsComp    = S.Results;
baseStil       = ResultsBase.stil;
b0             = ResultsBase.b0;
modesBase      = upper(string(ResultsBase.modes(:)));
imGEBase       = find(modesBase=="GE",1);
imPEBase       = find(modesBase=="PE",1);
bT             = ResultsBase.bT_values(:);
dynGE          = squeeze(ResultsBase.CEG(:,imGEBase,1));
dynPE          = squeeze(ResultsBase.CEG(:,imPEBase,1));
dynGE          = dynGE(:);
dynPE          = dynPE(:);
[bT,order]     = sort(bT);
dynGE          = dynGE(order);
dynPE          = dynPE(order);
severity       = (bT-b0)./abs(b0);
keep           = severity>=0.1-1e-12 & severity<=1.4+1e-12;
modesComp      = upper(string(ResultsComp.modes(:)));
imGEComp       = find(modesComp=="GE",1);
imPEComp       = find(modesComp=="PE",1);
bTComp         = ResultsComp.bT_values(:);
dynGEComp      = squeeze(ResultsComp.CEG(:,imGEComp,1));
dynPEComp      = squeeze(ResultsComp.CEG(:,imPEComp,1));
dynGEComp      = dynGEComp(:);
dynPEComp      = dynPEComp(:);
[bTComp,order] = sort(bTComp);
dynGEComp      = dynGEComp(order);
dynPEComp      = dynPEComp(order);
severityComp   = (bTComp-ResultsComp.b0)./abs(ResultsComp.b0);
keepComp       = severityComp>=0.1-1e-12 & severityComp<=1.4+1e-12;

%% Load the initial steady state
initialFiles   = dir(fullfile(outputDir,'steady_states','SS_initial*.mat'));
assert(numel(initialFiles)==1,'Expected one initial steady-state file in output/steady_states');
L0             = load(fullfile(initialFiles(1).folder,initialFiles(1).name),'Res');
Res0           = L0.Res;

%% Load the benchmark GE transition and terminal steady state
transitionFile = fullfile(baseDir,'transitions',sprintf('TR_GE_bT_%.3f_stil_%.4f_T%g_perds%d.mat',benchmarkBT,baseStil,Tfinal,perds));
terminalFile   = fullfile(baseDir,'steady_states',sprintf('SS_GE_bT_%.3f_stil_%.4f.mat',benchmarkBT,baseStil));

assert(isfile(transitionFile),'Missing benchmark transition: %s'  ,transitionFile);
assert(isfile(terminalFile),  'Missing benchmark steady state: %s',terminalFile);

LT       = load(transitionFile,'R');
R        = LT.R;
LB       = load(terminalFile,'Res');
ResBench = LB.Res;
assert(isfield(R,'g_t') && ~isempty(R.g_t),'The benchmark transition must store R.g_t');

%% Steady-state welfare for panel (c)
steadyCEG = nan(size(bT));
for ib = 1:numel(bT)
    steadyFile    = fullfile(baseDir,'steady_states',sprintf('SS_GE_bT_%.3f_stil_%.4f.mat',bT(ib),baseStil));
    L             = load(steadyFile,'Res');
    steadyCEG(ib) = welfare_ceg(L.Res.Welfare,Res0.Welfare,Res0);
end

%% Figure setup
fig = figure('Color','w','Visible',char(fig_visible),'Name','Economics Letters main results', ...
             'Renderer','painters','InvertHardcopy','off','Position',[60 60 1500*2/3 980*2/3]);
set(fig,'PaperPositionMode','auto');
tl = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');

%% Panel (a): CDF snapshots
axA        = nexttile(tl,1);
hold(axA,'on');
b          = R.gridd.b(:);
colors     = lines(max(numel(snapshotTimes),3));
hCDF       = gobjects(0);
labelsCDF  = strings(0);
for k = 1:numel(snapshotTimes)
    [~,n]              = min(abs(R.Time-snapshotTimes(k)));
    F                  = wealth_cdf(R.g_t(:,:,n),R.gridd);
    hCDF(end+1,1)      = plot(axA,b,F,'LineWidth',2,'Color',colors(k,:)); %#ok<AGROW>
    labelsCDF(end+1,1) = sprintf('$t=%g$',R.Time(n)); %#ok<AGROW>
end
Fterm              = wealth_cdf(ResBench.dens,ResBench.gridd);
hCDF(end+1,1)      = plot(axA,ResBench.gridd.b(:),Fterm,'k--','LineWidth',1.65);
labelsCDF(end+1,1) = "Terminal steady state";
xline(axA,b0,'k:','HandleVisibility','off');
xline(axA,benchmarkBT,'k-.','HandleVisibility','off');
xlim(axA,[-1 1]);
ylim(axA,[0 1]);
xlabel(axA,'Wealth, $b$','Interpreter','latex');
ylabel(axA,'CDF','Interpreter','latex');
title(axA,'(a) Distributional transition','Interpreter','latex');
legend(axA,hCDF,cellstr(labelsCDF),'Interpreter','latex','FontSize',legFS,'Location','southeast','Box','off');

%% Panel (b): prices
axB  = nexttile(tl,2);
hold(axB,'on');
Np   = min([numel(R.r_t),numel(R.w_t),numel(R.Time)]);
tp   = R.Time(1:Np);
wdev = 100.*(R.w_t(1:Np)./Res0.wage-1);
rdev = 100.*(R.r_t(1:Np)-Res0.r);
hW   = plot(axB,tp,wdev,'LineWidth',2);
hR   = plot(axB,tp,rdev,'LineWidth',2);
yline(axB,0,'k:','HandleVisibility','off');
xlim(axB,[0 100]);
xlabel(axB,'Time','Interpreter','latex');
ylabel(axB,'Deviation from initial SS','Interpreter','latex');
title(axB,'(b) Equilibrium prices','Interpreter','latex');
legend(axB,[hW hR],{'Wage \% dev.','Interest rate p.p. dev.'},'Interpreter','latex','FontSize',legFS,'Location','best','Box','off');

%% Panel (c): steady-state CEG
axC = nexttile(tl,3);
hold(axC,'on');
hSS = plot(axC,severity(keep),steadyCEG(keep),'-o','LineWidth',2,'MarkerSize',5.5,'Color',[0.78 0.10 0.10],'MarkerFaceColor','w');
yline(axC,0,'k:','HandleVisibility','off');
xlabel(axC,'$\chi=(\underline b_T-\underline b_0)/|\underline b_0|$','Interpreter','latex');
ylabel(axC,'Steady-state CEG (percent)','Interpreter','latex');
title(axC,'(c) Steady-state welfare','Interpreter','latex');
xlim(axC,[0.1 1.4]);

%% Panel (d): transition CEG
axD         = nexttile(tl,4);
hold(axD,'on');
geColor     = [0 0 0.60];
peColor     = [0.85 0.33 0.10];
fadeAmount  = 0.45;
geColorHigh = geColor + fadeAmount.*(1-geColor);
peColorHigh = peColor + fadeAmount.*(1-peColor);
hGE         = plot(axD,severity(keep),dynGE(keep),'-o','LineWidth',2,'MarkerSize',5.5,'Color',geColor,'MarkerFaceColor','w');
hPE         = plot(axD,severity(keep),dynPE(keep),'-o','LineWidth',2,'MarkerSize',5.5,'Color',peColor,'MarkerFaceColor','w');
hGEComp     = plot(axD,severityComp(keepComp),dynGEComp(keepComp),'-s','LineWidth',2,'MarkerSize',5.5, ...
                   'Color',geColorHigh,'MarkerFaceColor','w','HandleVisibility','off');
hPEComp     = plot(axD,severityComp(keepComp),dynPEComp(keepComp),'-s','LineWidth',2,'MarkerSize',5.5, ...
                   'Color',peColorHigh,'MarkerFaceColor','w','HandleVisibility','off');
yline(axD,0,'k:','HandleVisibility','off');
xlabel(axD,'$\chi=(\underline b_T-\underline b_0)/|\underline b_0|$','Interpreter','latex');
ylabel(axD,'Transition CEG (percent)','Interpreter','latex');
title(axD,'(d) Transition welfare','Interpreter','latex');
lgdD = legend(axD,[hGE hPE],{'General equilibrium','Partial equilibrium'},'Interpreter','latex','FontSize',legFS,'Location','southwest','Box','off');
xlim(axD,[0.1 1.4]);

%% Common axes style
for ax = [axA axB axC axD]
    grid(ax,'on');
    box(ax,'on');
    set(ax, ...
        'Layer','bottom', ...
        'GridColor',[0.82 0.82 0.82], ...
        'GridAlpha',1, ...
        'MinorGridAlpha',1, ...
        'XMinorGrid','off', ...
        'YMinorGrid','off', ...
        'SortMethod','childorder', ...
        'FontSize',fontSize, ...
        'TickLabelInterpreter','latex');
end
uistack(hCDF,'top');
uistack([hW hR],'top');
uistack(hSS,'top');
uistack([hGE hPE hGEComp hPEComp],'top');
drawnow;

%% Export to EPS, PDF, and PNG
if ~isfolder(figure_dir)
    mkdir(figure_dir);
end
epsFile          = fullfile(figure_dir,'Figure1.eps');
pdfFile          = fullfile(figure_dir,'Figure1.pdf');
pngFile          = fullfile(figure_dir,'Figure1.png');
set(fig,'Renderer','painters','Color','w','InvertHardcopy','off');
set(fig,'PaperPositionMode','auto');
print(fig,epsFile,'-depsc2','-painters','-r600');
exportgraphics(fig,pdfFile,'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,pngFile,'Resolution',300,'BackgroundColor','white');
Out.figure       = fig;
Out.axes         = struct('CDF',axA,'Prices',axB,'SteadyCEG',axC,'DynamicCEG',axD);
Out.legend       = lgdD;
Out.epsfile      = string(epsFile);
Out.pdffile      = string(pdfFile);
Out.pngfile      = string(pngFile);
Out.transition   = string(transitionFile);
Out.benchmark_bT = benchmarkBT;

end

function F = wealth_cdf(g,gridd)
% Wealth CDF
    if isfield(gridd,'bdelta')
        bdelta = gridd.bdelta(:);
    else
        bdelta = gridd.baydelta(:,1);
    end
    mass = sum(g,2).*bdelta;
    mass = max(mass,0);
    F    = cumsum(mass./sum(mass));
    F    = min(max(F,0),1);
end

function ceg = welfare_ceg(W1,W0,Res0)
    % CEG
    if isfield(Res0,'param') && isfield(Res0.param,'s')
        sigma = Res0.param.s;
    else
        sigma = Res0.crra;
    end
    if isfield(Res0,'param') && isfield(Res0.param,'rho')
        rho = Res0.param.rho;
    else
        rho = Res0.rho;
    end
    if isfield(Res0,'param') && isfield(Res0.param,'constant')
        constant = Res0.param.constant;
    else
        constant = 0;
    end
    
    if abs(sigma-1)<1e-10
        ceg   = 100*(exp(rho*(W1-W0))-1);
    else
        shift = constant/(rho*(1-sigma));
        ratio = (W1+shift)/(W0+shift);
        if ratio<=0
            ceg = NaN;
        else
            ceg = 100*(ratio^(1/(1-sigma))-1);
        end
    end

end
