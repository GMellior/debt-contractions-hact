function f = plot_fig_pgsearch85(st,bgrid,M,bT,astar,figure_dir,fig_visible)
% Figure 2 of the online appendix: search over ordered switch-on dates (Section 2)
% (a) welfare along the search; (b) the path at several steps, linear start; (c) date at which
% the limit reaches bT along the search; (d) starting paths and end points
% st    : state of the search (section2_search.m), one element per starting path
% astar : best one-step tightening on the common time grid

cols  = [235 104 52; 27 175 122; 42 120 214; 109 80 214]/255;
ink2  = [82 81 78]/255;
gridc = [225 224 217]/255;
sty   = @(ax) set(ax,'GridColor',gridc,'GridAlpha',1,'XColor',ink2,'YColor',ink2,'TickDir','out','FontSize',10);
tt    = linspace(0,16,3201);
nS    = numel(st);

% Operative limit at the dates tt, for a set of switch-on dates T: the grid point above the
% points already switched on (bT once all M are switched on)
H2    = st(2).hist;
its   = unique([1 5 15 30 45 size(H2,1)]);
Tlist = [arrayfun(@(q) H2(q,3:2+M),its,'UniformOutput',false), {astar*ones(1,M)}, ...
         arrayfun(@(s) st(s).hist(1,3:2+M),1:nS,'UniformOutput',false), arrayfun(@(s) st(s).t(:)',1:nS,'UniformOutput',false)];
Blist = cell(size(Tlist));
for j=1:numel(Tlist)
    b = zeros(size(tt));
    for n=1:numel(tt)
        k = sum(Tlist{j}<tt(n));
        if k>=M
            b(n) = bT;
        else
            b(n) = bgrid(k+1);
        end
    end
    Blist{j} = b;
end
nI    = numel(its);
B_its = Blist(1:nI);
B_opt = Blist{nI+1};
B_0   = Blist(nI+2:nI+1+nS);
B_1   = Blist(nI+2+nS:end);

f = figure('Color','w','Units','centimeters','Position',[2 2 24 17],'Visible',fig_visible);
t = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');

%% (a) Welfare along the search
ax = nexttile(t,1);
hold on
hh = gobjects(nS,1);
for s=1:nS
    H     = st(s).hist;
    hh(s) = plot(1:size(H,1),H(:,2),'-o','Color',cols(s,:),'LineWidth',1.8,'MarkerSize',3,'MarkerFaceColor',cols(s,:));
end
yline(0.525,':','Color',ink2);
text(9,0.529,'best one-step tightening, a^* \approx 8.2 (CEG = 0.525)','Color',ink2,'FontSize',8,'VerticalAlignment','bottom');
xlabel('step of the search');
ylabel('transition CEG (%)');
ylim([0.1 0.56]);
legend(hh,{'immediate','linear over 10 years','back-loaded','one-step at year 14'},'Location','southeast','Box','off','FontSize',8);
title('(a) Welfare along the search','FontWeight','normal');
grid on
box off
sty(ax);

%% (b) The path during the search, linear start
ax   = nexttile(t,2);
hold on
hs   = gobjects(nI,1);
mix  = linspace(0.70,0,nI);
dark = linspace(1,0.6,nI);
for q=1:nI
    cq    = (cols(2,:)*dark(q))*(1-mix(q)) + mix(q)*[1 1 1];
    hs(q) = plot(tt,B_its{q},'-','Color',cq,'LineWidth',1.8);
end
ho = plot(tt,B_opt,'k--','LineWidth',1.4);
legend([hs; ho],[arrayfun(@(k) sprintf('step %d',k),its,'UniformOutput',false), {'one-step at a^*'}], ...
       'Location','southeast','Box','off','FontSize',8);
xlabel('t (years)');
ylabel('operative debt limit b_t');
ylim([-1.05 -0.45]);
xlim([0 16]);
title('(b) The path during the search (linear start)','FontWeight','normal');
grid on
box off
sty(ax);

%% (c) Date at which the limit reaches bT
ax = nexttile(t,3);
hold on
for s=1:nS
    H = st(s).hist;
    plot(1:size(H,1),max(H(:,3:2+M),[],2),'-o','Color',cols(s,:),'LineWidth',1.8,'MarkerSize',3,'MarkerFaceColor',cols(s,:));
end
yline(astar,'--','Color',ink2);
text(55,astar-1.3,'a^* \approx 8.2','Color',ink2,'FontSize',9,'HorizontalAlignment','center');
xlabel('step of the search');
ylabel('years');
ylim([0 15]);
title('(c) Date at which the limit reaches -0.5','FontWeight','normal');
grid on
box off
sty(ax);

%% (d) Starting paths and end points
ax = nexttile(t,4);
hold on
for s=1:nS
    plot(tt,B_0{s},':','Color',cols(s,:),'LineWidth',1.2);
    plot(tt,B_1{s},'-','Color',cols(s,:),'LineWidth',2.2);
end
xlabel('t (years)');
ylabel('operative debt limit b_t');
ylim([-1.05 -0.45]);
xlim([0 16]);
title('(d) Starting paths (dotted) and end points (solid)','FontWeight','normal');
grid on
box off
sty(ax);

%% Export
exportgraphics(f,fullfile(figure_dir,'fig_pgsearch85.png'),'Resolution',200);
fprintf('Search figure written to %s\n',figure_dir)

end
