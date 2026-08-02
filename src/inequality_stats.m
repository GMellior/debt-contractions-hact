function S = inequality_stats(gridd,g,c)
% Wealth and consumption Gini, Lorenz curve, etc.

prob           = g.*gridd.baydelta;
% mass           = sum(prob,'all');
% prob           = prob./mass;
% S.mass         = mass;
S.mean_wealth  = sum(prob.*gridd.bb,'all');
S.var_wealth   = sum(prob.*gridd.bb.^2,'all')-S.mean_wealth^2;
S.debtor_share = sum(prob(gridd.bb<0),'all');
x              = gridd.bb(:);
p              = prob(:);
keep           = isfinite(x) & isfinite(p) & p>0;
x              = x(keep);
p              = p(keep);
% p              = p./sum(p);
[x,order]      = sort(x);
p              = p(order);
Pprev          = [0;cumsum(p(1:end-1))];
Sprev          = [0;cumsum(p(1:end-1).*x(1:end-1))];
mean_x         = sum(p.*x);

if mean_x<=100*eps(max(1,max(abs(x))))
    S.gini_wealth = NaN;
else
    S.gini_wealth = sum(p.*(x.*Pprev-Sprev))./mean_x;
end

S.lorenz_population = [0;cumsum(p)];
if abs(mean_x)<=100*eps(max(1,max(abs(x))))
    S.lorenz_wealth = nan(size(S.lorenz_population));
else
    S.lorenz_wealth = [0;cumsum(p.*x)./mean_x];
end

%%% Old method
% pop     = [0;cumsum(sum(g,2).*gridd.bdelta)];
% Lorenzw = cumsum([0;gridd.b.*sum(g,2).*gridd.bdelta])/sum([0;gridd.b.*sum(g,2).*gridd.bdelta]);
% Bg      = trapz(pop,Lorenzw);
% Ag      = 0.5-Bg;
% Giniw   = Ag/(Ag+Bg);
% disp([Giniw,S.gini_wealth])
% plot(pop,Lorenzw);grid on;hold on
% plot(S.lorenz_population,S.lorenz_wealth)

% Consumption Gini...
if nargin<3 || isempty(c) || any(~isfinite(c(:)))
    S.mean_consumption = NaN;
    S.gini_consumption = NaN;
else
    S.mean_consumption = sum(prob.*c,'all');
    x                  = c(:);
    p                  = prob(:);
    keep               = isfinite(x) & isfinite(p) & p>0;
    x                  = x(keep);
    p                  = p(keep);
    p                  = p./sum(p);
    [x,order]          = sort(x);
    p                  = p(order);
    Pprev              = [0;cumsum(p(1:end-1))];
    Sprev              = [0;cumsum(p(1:end-1).*x(1:end-1))];
    mean_x             = sum(p.*x);

    if mean_x<=100*eps(max(1,max(abs(x))))
        S.gini_consumption = NaN;
    else
        S.gini_consumption = sum(p.*(x.*Pprev-Sprev))./mean_x;
    end
end

end
