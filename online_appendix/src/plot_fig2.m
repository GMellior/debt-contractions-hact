function fig = plot_fig2(Paths,Ann,Res0,tau_shape,figure_dir,fig_visible)
% Figure 1 of the online appendix: implementation paths, prices, consumption, and welfare
% Saved as Fig2 (.eps, .pdf, .png), the file name the appendix uses
% Paths : paths that reach the terminal limit at tau_shape and linear phase-ins (section1_paths.m, part 1)
% Ann   : contractions announced at t = 0 and implemented at tau, and the best path (part 3)

pick     = @(mode,bT,lab) Paths(strcmp({Paths.mode},mode) & abs([Paths.bT]-bT)<1e-12 & strcmp({Paths.label},lab));
b0       = Res0.inpvec(1);
C0       = Res0.AggC;
bT       = Ann(1).bT;                                % panels (a)-(c): chi = 0.5
fontSize = 13;
legFS    = 11;

fig = figure('Color','w','Visible',fig_visible,'Renderer','painters','InvertHardcopy','off', ...
             'Position',[60 60 1500*2/3 980*2/3]);
set(fig,'PaperPositionMode','auto');
tl  = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');

%% Panels (a)-(c): paths of the limit, the wage, and aggregate consumption

show  = {'immediate','linear_5','linear_10','linear_20', ...
         sprintf('front_%g',tau_shape),sprintf('back_%g',tau_shape),sprintf('announce_%g',tau_shape)};
names = {'Immediate','Linear, $\tau=5$','Linear, $\tau=10$','Linear, $\tau=20$', ...
         'Front-loaded, $\tau=10$','Back-loaded, $\tau=10$','Announced, $\tau=10$'};
base  = lines(7);
cols  = [0 0 0; base(1,:); base(2,:); base(3,:); base(4,:); base(5,:); base(6,:)];
sty   = {'-','-','-','-','--','--',':'};
axA   = nexttile(tl,1);
axB   = nexttile(tl,2);
axC   = nexttile(tl,3);
hold(axA,'on');
hold(axB,'on');
hold(axC,'on');
h     = gobjects(numel(show),1);
for k=1:numel(show)
    G    = pick('GE',bT,show{k});
    tt   = G.Time(2:end);
    ts   = G.Time(1:end-1);
    h(k) = stairs(axA,[0;tt],[b0;G.b_path],'LineWidth',1.8,'Color',cols(k,:),'LineStyle',sty{k});
    plot(axB,ts,100*(G.w_t/G.w0-1),'LineWidth',1.8,'Color',cols(k,:),'LineStyle',sty{k});
    plot(axC,ts,100*(G.C_t/C0-1),'LineWidth',1.8,'Color',cols(k,:),'LineStyle',sty{k});
end
xlim(axA,[0 25]);
ylim(axA,[-1.05 -0.45]);
xlabel(axA,'Time','Interpreter','latex');
ylabel(axA,'Debt limit, $\underline{b}_t$','Interpreter','latex');
title(axA,'(a) Debt-limit paths ($\chi=0.5$)','Interpreter','latex');
legend(axA,h,names,'Interpreter','latex','Location','southeast','Box','off','FontSize',legFS);
xlim(axB,[0 100]);
xlabel(axB,'Time','Interpreter','latex');
ylabel(axB,'Wage, \% dev. from initial SS','Interpreter','latex');
title(axB,'(b) Wage','Interpreter','latex');
xlim(axC,[0 40]);
xlabel(axC,'Time','Interpreter','latex');
ylabel(axC,'Consumption, \% dev. from initial SS','Interpreter','latex');
yline(axC,0,'k:','HandleVisibility','off');
title(axC,'(c) Aggregate consumption','Interpreter','latex');

%% Panel (d): transition welfare

axD     = nexttile(tl,4);
hold(axD,'on');
tauv    = [0 1 2.5 5 10 20];
labs    = {'immediate','linear_1','linear_2.5','linear_5','linear_10','linear_20'};
geColor = [0 0 0.60];
peColor = [0.85 0.33 0.10];
fade    = 0.45;
geHigh  = geColor + fade.*(1-geColor);
peHigh  = peColor + fade.*(1-peColor);
mk      = {'-o','-s'};
hh      = gobjects(0);
nn      = {};

% Linear phase-ins (solid) and contractions announced at t = 0 and implemented at tau (dashed)
for ib=1:numel(Ann)
    ge = nan(size(tauv));
    pe = nan(size(tauv));
    for k=1:numel(tauv)
        ge(k) = pick('GE',Ann(ib).bT,labs{k}).CEG;
        pe(k) = pick('PE',Ann(ib).bT,labs{k}).CEG;
    end
    cg = geColor;
    cp = peColor;
    if ib==2
        cg = geHigh;
        cp = peHigh;
    end
    hh(end+1) = plot(axD,tauv,ge,mk{ib},'LineWidth',2,'MarkerSize',5.5,'Color',cg,'MarkerFaceColor','w'); %#ok<AGROW>
    nn{end+1} = sprintf('GE, $\\chi=%g$',Ann(ib).bT-b0);                                                  %#ok<AGROW>
    hh(end+1) = plot(axD,tauv,pe,mk{ib},'LineWidth',2,'MarkerSize',5.5,'Color',cp,'MarkerFaceColor','w'); %#ok<AGROW>
    nn{end+1} = sprintf('PE, $\\chi=%g$',Ann(ib).bT-b0);                                                  %#ok<AGROW>
    plot(axD,Ann(ib).tau,Ann(ib).GE,'--','LineWidth',1.8,'Color',cg,'HandleVisibility','off');
    plot(axD,Ann(ib).tau,Ann(ib).PE,'--','LineWidth',1.8,'Color',cp,'HandleVisibility','off');
end

% Front- and back-loaded paths at tau_shape, chi = 0.5
alt  = {sprintf('front_%g',tau_shape),'^'; sprintf('back_%g',tau_shape),'v'};
altn = {'Front-loaded','Back-loaded'};
gray = [0.2 0.2 0.2];
for a=1:2
    G         = pick('GE',bT,alt{a,1});
    P         = pick('PE',bT,alt{a,1});
    hh(end+1) = plot(axD,tau_shape,G.CEG,alt{a,2},'MarkerSize',8,'Color',gray,'MarkerFaceColor',gray); %#ok<AGROW>
    nn{end+1} = [altn{a} ', $\tau=10$'];                                                                 %#ok<AGROW>
    plot(axD,tau_shape,P.CEG,alt{a,2},'MarkerSize',8,'Color',gray,'MarkerFaceColor',gray,'HandleVisibility','off');
end

% Legend entry for the dashed lines, and the best path in the family (stars)
hh(end+1) = plot(axD,nan,nan,'--','LineWidth',1.8,'Color',gray);
nn{end+1} = 'Announced, implemented at $\tau$';
for ib=1:numel(Ann)
    cg = geColor;
    if ib==2
        cg = geHigh;
    end
    hd = plot(axD,Ann(ib).opt_a,Ann(ib).opt_GE,'p','MarkerSize',12,'Color',cg,'MarkerFaceColor',cg);
    if ib==1
        hh(end+1) = hd;                                                                                  %#ok<AGROW>
        nn{end+1} = 'Best path (see text)';                                                              %#ok<AGROW>
    else
        set(hd,'HandleVisibility','off');
    end
end
yline(axD,0,'k:','HandleVisibility','off');
xlim(axD,[-0.5 20.5]);
ylim(axD,[-1.5 2.9]);
yticks(axD,-1.5:0.5:2.5);
xlabel(axD,'Phase-in length or implementation date, $\tau$','Interpreter','latex');
ylabel(axD,'Transition CEG (percent)','Interpreter','latex');
title(axD,'(d) Transition welfare','Interpreter','latex');
legend(axD,hh,nn,'Interpreter','latex','Location','north','NumColumns',2,'Box','off','FontSize',legFS-1);

for ax=[axA axB axC axD]
    grid(ax,'on');
    box(ax,'on');
    set(ax,'Layer','bottom','GridColor',[0.82 0.82 0.82],'GridAlpha',1,'FontSize',fontSize,'TickLabelInterpreter','latex');
end

%% Export
drawnow;
print(fig,fullfile(figure_dir,'Fig2.eps'),'-depsc2','-painters','-r600');
exportgraphics(fig,fullfile(figure_dir,'Fig2.pdf'),'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,fullfile(figure_dir,'Fig2.png'),'Resolution',300,'BackgroundColor','white');
fprintf('Figure 1 (Fig2) written to %s\n',figure_dir)

end
