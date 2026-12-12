function paper_fig2()
%% Figure 2 of the paper: paths of the debt limit and transition welfare (chi = 0.5)
% Draws the figure from the saved results of section1_paths.m (output/section1)
% Saved as figures/Fig2_paths (.pdf, .png), the file name the paper uses

REPO_ROOT  = fileparts(mfilename('fullpath'));
data_dir   = fullfile(REPO_ROOT,'output','section1');
figure_dir = fullfile(REPO_ROOT,'figures');

L     = load(fullfile(data_dir,'S1_paths.mat'),'Paths');
Paths = L.Paths;
L     = load(fullfile(data_dir,'S1_announced.mat'),'Ann');
Ann   = L.Ann(1);                                % chi = 0.5

pick     = @(mode,bT,lab) Paths(strcmp({Paths.mode},mode) & abs([Paths.bT]-bT)<1e-12 & strcmp({Paths.label},lab));
b0       = -1;
bT       = Ann.bT;
tau_s    = 10;                                   % Date of the front-loaded, back-loaded and announced paths
fontSize = 13;

fig = figure('Color','w','Visible','off','Renderer','painters','InvertHardcopy','off','Position',[60 60 1000 360]);
set(fig,'PaperPositionMode','auto');
tl  = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');

%% Panel (a): paths of the debt limit

show  = {'immediate','linear_10',sprintf('front_%g',tau_s),sprintf('back_%g',tau_s),sprintf('announce_%g',tau_s)};
names = {'Immediate','Linear','Front-loaded','Back-loaded','Announced, one step at 10','Best, one step at about 8'};
base  = lines(7);
cols  = [0 0 0; base(2,:); base(4,:); base(5,:); base(6,:)];
sty   = {'-','-','--','--',':'};
axA   = nexttile(tl,1);
hold(axA,'on');
h     = gobjects(numel(show)+1,1);
for k=1:numel(show)
    G    = pick('GE',bT,show{k});
    h(k) = stairs(axA,[0;G.Time(2:end)],[b0;G.b_path],'LineWidth',1.8,'Color',cols(k,:),'LineStyle',sty{k});
end
h(end) = plot(axA,[0 Ann.opt_a Ann.opt_a 25],[b0 b0 bT bT],'-.','LineWidth',1.8,'Color',base(7,:));
xlim(axA,[0 12]);
ylim(axA,[-1.12 -0.45]);
yticks(axA,-1:0.1:-0.5);
xlabel(axA,'Time','Interpreter','latex');
ylabel(axA,'Debt limit, $\underline{b}_t$','Interpreter','latex');
title(axA,'(a) Paths of the debt limit','Interpreter','latex');

%% Panel (b): transition welfare

axB     = nexttile(tl,2);
hold(axB,'on');
tauv    = [0 1 2.5 5 10 20];
labs    = {'immediate','linear_1','linear_2.5','linear_5','linear_10','linear_20'};
geColor = [0 0 0.60];
peColor = [0.85 0.33 0.10];
gray    = [0.2 0.2 0.2];
ge      = arrayfun(@(k) pick('GE',bT,labs{k}).CEG,1:numel(tauv));
pe      = arrayfun(@(k) pick('PE',bT,labs{k}).CEG,1:numel(tauv));
hh      = gobjects(0);
nn      = {};

% Linear phase-ins (solid) and contractions announced at t = 0 and implemented at tau (dashed)
hh(end+1) = plot(axB,tauv,ge,'-o','LineWidth',2,'MarkerSize',5.5,'Color',geColor,'MarkerFaceColor','w');
nn{end+1} = 'General equilibrium';
hh(end+1) = plot(axB,tauv,pe,'-o','LineWidth',2,'MarkerSize',5.5,'Color',peColor,'MarkerFaceColor','w');
nn{end+1} = 'Partial equilibrium';
plot(axB,Ann.tau,Ann.GE,'--','LineWidth',1.8,'Color',geColor);
plot(axB,Ann.tau,Ann.PE,'--','LineWidth',1.8,'Color',peColor);
hh(end+1) = plot(axB,nan,nan,'-','LineWidth',1.8,'Color',gray);
nn{end+1} = 'Linear phase-in of length $\tau$';
hh(end+1) = plot(axB,nan,nan,'--','LineWidth',1.8,'Color',gray);
nn{end+1} = 'Announced, one step at $\tau$';

% Front- and back-loaded paths that reach the terminal limit at tau_s
alt = {sprintf('front_%g',tau_s),'^','Front-loaded'; sprintf('back_%g',tau_s),'v','Back-loaded'};
for a=1:2
    hh(end+1) = plot(axB,tau_s,pick('GE',bT,alt{a,1}).CEG,alt{a,2},'MarkerSize',8,'Color',gray,'MarkerFaceColor',gray); %#ok<AGROW>
    nn{end+1} = alt{a,3};                                                                                           %#ok<AGROW>
    plot(axB,tau_s,pick('PE',bT,alt{a,1}).CEG,alt{a,2},'MarkerSize',8,'Color',gray,'MarkerFaceColor',gray);
end

% Star: best announced one-step tightening from the Section 1 search, whose date step is 0.125 years (a = 8.125).
% The search over all monotone paths in Online Appendix Section 2 finds about 8.2 years.
hh(end+1) = plot(axB,Ann.opt_a,Ann.opt_GE,'p','MarkerSize',13,'Color',geColor,'MarkerFaceColor',geColor);
nn{end+1} = 'Best path';
yline(axB,0,'k:');
xlim(axB,[-0.5 20.5]);
ylim(axB,[-1.1 1.1]);
yticks(axB,-1:0.5:1);
xlabel(axB,'Phase-in length or implementation date, $\tau$','Interpreter','latex');
ylabel(axB,'Transition CEG (percent)','Interpreter','latex');
title(axB,'(b) Transition welfare','Interpreter','latex');

for ax=[axA axB]
    grid(ax,'on');
    box(ax,'on');
    set(ax,'Layer','bottom','GridColor',[0.82 0.82 0.82],'GridAlpha',1,'FontSize',fontSize,'TickLabelInterpreter','latex');
end
drawnow;

%% Legends: two per panel, at fixed positions (pixels from the lower-left corner of the figure)
% Each legend is drawn on an invisible axes laid over its panel, with copies of the line styles

leg_ax  = {axA,        axA,        axB,     axB};
leg_h   = {h(1:4),     h(5:6),     hh(1:3), hh(4:7)};
leg_txt = {names(1:4), names(5:6), nn(1:3), nn(4:7)};
leg_fs  = [10 10 9 9];                           % Fsize
leg_xy  = [85 234; 274 62; 557 274; 769 259];    % Lower-left corner
for k=1:4
    ov = axes(fig,'Units','pixels','Position',getpixelposition(leg_ax{k},true),'Visible','off');
    hold(ov,'on');
    hs = leg_h{k};
    d  = gobjects(numel(hs),1);
    for j=1:numel(hs)
        d(j) = plot(ov,nan,nan,'Color',hs(j).Color,'LineStyle',hs(j).LineStyle,'LineWidth',hs(j).LineWidth, ...
                    'Marker',hs(j).Marker,'MarkerSize',hs(j).MarkerSize,'MarkerFaceColor',hs(j).MarkerFaceColor);
    end
    lg               = legend(ov,d,leg_txt{k},'Interpreter','latex','Box','off','FontSize',leg_fs(k));
    lg.ItemTokenSize = [15 18];
    lg.Units         = 'pixels';
    lg.Position(1:2) = leg_xy(k,:);
end

drawnow;
exportgraphics(fig,fullfile(figure_dir,'Fig2_paths.pdf'),'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,fullfile(figure_dir,'Fig2_paths.png'),'Resolution',300,'BackgroundColor','white');
close(fig);
fprintf('Figure 2 of the paper (Fig2_paths) written to %s\n',figure_dir)

end
