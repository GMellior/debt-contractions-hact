function f = plot_fig_wage_pos(o,eta,Tmax,figure_dir,fig_visible)
% Figure 3 of the online appendix: wage-indexed limit, positive TFP shock (Section 7.1)
% (a) the indexed limit on the grid and -(w_t/w_0)^eta; (b) share of households with debt below
% the original limit of -1; (c) capital and (d) aggregate consumption, in % deviation
% o    : one shock from section7_1_wage.m (fixed limit o.F, indexed limit o.R)
% Tmax : years shown. Consumption is shown on each time interval, without averaging

F     = o.F;
R     = o.R;
cF    = [0 0 0];
cE    = [33 102 172]/255;
ink2  = [82 81 78]/255;
gridc = [225 224 217]/255;
sty   = @(ax) set(ax,'GridColor',gridc,'GridAlpha',1,'XColor',ink2,'YColor',ink2,'TickDir','out','FontSize',10);
mid   = @(X) 0.5*(X.Time(1:end-1)+X.Time(2:end));
sel   = @(X) mid(X)<=Tmax;

f  = figure('Color','w','Units','centimeters','Position',[2 2 24 16],'Visible',fig_visible);
tl = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');

%% (a) Debt limit
ax = nexttile(tl);
hold on
t  = mid(F);
s  = sel(F);
h1 = plot(t(s),F.b_path(s),'-','Color',cF,'LineWidth',1.6);
t  = mid(R);
s  = sel(R);
h2 = stairs(t(s),R.b_path(s),'-','Color',cE,'LineWidth',1.6);
h3 = plot(t(s),-(R.w_t(s)/o.w0).^eta,'k:','LineWidth',1.2);
legend([h1 h2 h3],{'fixed limit','indexed limit on the grid',sprintf('-(w_t/w_0)^%d',eta)},'Location','southeast','Box','off','FontSize',8);
xlabel('years after the shock');
xlim([0 Tmax]);
ylim([min(R.b_path)-0.03 -0.97]);
title('(a) Debt limit','FontWeight','normal');
grid on
box off
sty(ax);

%% (b) Households with debt below -1
ax = nexttile(tl);
hold on
t  = R.Time;
s  = t<=Tmax;
plot(t(s),R.legacy_mass(s),'-','Color',cE,'LineWidth',1.8);
xlabel('years after the shock');
xlim([0 Tmax]);
ylim([0 0.5]);
title('(b) Mass of households with debt below -1','FontWeight','normal');
grid on
box off
sty(ax);

%% (c) Capital
ax = nexttile(tl);
hold on
s  = F.Time<=Tmax;
plot(F.Time(s),100*(F.K_t(s)/F.K_t(1)-1),'-','Color',cF,'LineWidth',1.6);
s  = R.Time<=Tmax;
plot(R.Time(s),100*(R.K_t(s)/R.K_t(1)-1),'-','Color',cE,'LineWidth',1.6);
legend({'fixed limit','indexed limit'},'Location','northeast','Box','off','FontSize',8);
xlabel('years after the shock');
xlim([0 Tmax]);
title('(c) Capital, % dev.','FontWeight','normal');
grid on
box off
sty(ax);

%% (d) Aggregate consumption
ax = nexttile(tl);
hold on
t  = mid(F);
s  = sel(F);
plot(t(s),100*(F.C_t(s)/F.C_t(end)-1),'-','Color',cF,'LineWidth',1.6);
t  = mid(R);
s  = sel(R);
plot(t(s),100*(R.C_t(s)/R.C_t(end)-1),'-','Color',cE,'LineWidth',1.6);
xlabel('years after the shock');
xlim([0 Tmax]);
title('(d) Aggregate consumption, % dev.','FontWeight','normal');
grid on
box off
sty(ax);

%% Export
exportgraphics(f,fullfile(figure_dir,'fig_wage_pos.png'),'Resolution',200);
exportgraphics(f,fullfile(figure_dir,'fig_wage_pos.pdf'),'ContentType','vector');
fprintf('Wage-indexed limit figure written to %s\n',figure_dir)

end
