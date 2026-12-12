function f = plot_fig_regimes(S1,S2,PFf,Vval,RS,figure_dir,fig_visible)
% Figure 4 of the online appendix: credit regimes (Section 7.2)
% (a) capital in a 150-year window: simulation and the law of motion in (log K, D) alone
% (b) den Haan forecast errors over the whole simulation: laws of motion in log K and in (log K, D)
% (c) rare switches vs the perfect-foresight transition of the paper (tightening)
% (d) capital after a crunch vs perfect foresight
% S1, S2 : solutions with the laws of motion in log K and in (log K, D)
% Vval   : rare-switch checks shown in (c), {eps = 1e-2, eps = 1e-4}
% RS     : risky loose steady state and crunch responses of S2

if ~(S1.converged && S2.converged)
    error('The solutions in the figure have not converged')
end
cF    = [0 0 0];
cE    = [33 102 172]/255;
cO    = [214 96 39]/255;
ink2  = [82 81 78]/255;
gridc = [225 224 217]/255;
shade = [0.91 0.91 0.89];
sty   = @(ax) set(ax,'GridColor',gridc,'GridAlpha',1,'XColor',ink2,'YColor',ink2,'TickDir','out','FontSize',10);

f  = figure('Color','w','Units','centimeters','Position',[2 2 24 16],'Visible',fig_visible);
tl = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');

%% (a) Capital: simulation and law of motion
ax  = nexttile(tl);
hold on
t   = S2.Sim.t;
win = t>=1000 & t<=1150;
tw  = t(win);
y   = S2.Sim.K(win);
yr  = [min(y) max(y)];
pad = 0.15*diff(yr);
yr  = yr+[-pad pad];
sp  = [S2.spath; S2.spath(end)];
d   = diff([0; sp(win)==2; 0]);
a   = find(d==1);
b   = find(d==-1)-1;
for k=1:numel(a)
    patch(ax,[tw(a(k)) tw(b(k)) tw(b(k)) tw(a(k))],[yr(1) yr(1) yr(2) yr(2)],shade,'EdgeColor','none','HandleVisibility','off');
end
h1 = plot(ax,tw,y,'-','Color',cF,'LineWidth',1.8);
h2 = plot(ax,tw,S2.DH.Ktil(win),'--','Color',cE,'LineWidth',1.5);
ylim(ax,yr);
xlim(ax,[tw(1) tw(end)]);
xlabel(ax,'simulated year (shaded: tight regime)');
title(ax,'(a) Capital: simulation and law of motion','FontWeight','normal');
grid(ax,'on');
box(ax,'off');
sty(ax);
legend(ax,[h1 h2],{'simulated distribution','law of motion in (log K, D) alone'},'Location','northwest','Box','off','FontSize',8);

%% (b) Forecast errors
ax = nexttile(tl);
hold on
e1 = 100*(log(S1.DH.Ktil)-log(S1.Sim.K));
e2 = 100*(log(S2.DH.Ktil)-log(S2.Sim.K));
g1 = plot(ax,S1.Sim.t,e1,'-','Color',cO,'LineWidth',0.9);
g2 = plot(ax,S2.Sim.t,e2,'-','Color',cE,'LineWidth',0.9);
yline(ax,0,'-','Color',[0.6 0.6 0.6],'LineWidth',0.5,'HandleVisibility','off');
xlim(ax,[S1.P.num.burn S1.Sim.t(end)]);
xlabel(ax,'simulated year');
title(ax,'(b) Forecast error of capital, %','FontWeight','normal');
grid(ax,'on');
box(ax,'off');
sty(ax);
legend(ax,[g1 g2],{'law of motion in log K','in log K and aggregate debt D'},'Location','southwest','Box','off','FontSize',8);

%% (c) Rare switches vs perfect foresight
ax   = nexttile(tl);
hold on
K0   = PFf.K(1);
hp   = plot(ax,PFf.Time,100*log(PFf.K/K0),'-','Color',cF,'LineWidth',2.2);
labs = {'\lambda = 10^{-2}','\lambda = 10^{-4}'};
cc   = {cO,cE};
ls   = {'--',':'};
hv   = gobjects(1,2);
for i=1:2
    hv(i) = plot(ax,Vval{i}.t,100*log(Vval{i}.K/K0),ls{i},'Color',cc{i},'LineWidth',1.7);
end
xlim(ax,[0 300]);
xlabel(ax,'years since the tightening');
title(ax,'(c) Capital, rare switches vs perfect foresight, %','FontWeight','normal');
grid(ax,'on');
box(ax,'off');
sty(ax);
legend(ax,[hp hv],[{'perfect foresight (paper)'} labs],'Location','southeast','Box','off','FontSize',8);

%% (d) Capital after a crunch
ax = nexttile(tl);
hold on
tt = RS.t;
T  = 30;
s  = tt<=T;
patch(ax,[0 5 5 0],[-0.1 -0.1 2 2],shade,'EdgeColor','none','HandleVisibility','off');
yline(ax,0,'-','Color',[0.6 0.6 0.6],'LineWidth',0.5,'HandleVisibility','off');
h0 = plot(ax,tt(s),RS.irf_pf(s),'-','Color',cF,'LineWidth',2.2);
ok = tt<=min(RS.perm_exit,T);
h1 = plot(ax,tt(ok),RS.irf_perm(ok),'--','Color',cE,'LineWidth',1.6);
h2 = plot(ax,tt(s),RS.irf_c5(s),'-.','Color',cO,'LineWidth',1.6);
xlim(ax,[0 T]);
ylim(ax,[-0.1 2]);
xlabel(ax,'years since the crunch (shaded: first 5 years)');
title(ax,'(d) Capital after a crunch, %','FontWeight','normal');
grid(ax,'on');
box(ax,'off');
sty(ax);
legend(ax,[h0 h1 h2],{'perfect foresight, permanent','crunch not yet ended','crunch ends at year 5'},'Location','northwest','Box','off','FontSize',8);

%% Export
exportgraphics(f,fullfile(figure_dir,'fig_regimes.png'),'Resolution',200);
exportgraphics(f,fullfile(figure_dir,'fig_regimes.pdf'),'ContentType','vector');
fprintf('Credit-regime figure written to %s\n',figure_dir)

end
