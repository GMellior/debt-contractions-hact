function [Tg,bp] = path_from_crossings(tau,Tbase,bgr)
% Time grid and path of the operative limit from the crossing dates (Online Appendix Section 7.1)
% The crossing dates are added to the time grid Tbase. On each interval, grid point i is below the
% limit if tau(i,1) < t < tau(i,2), and the operative limit is set between the highest such point
% and the next one (bgr(1) if there is none)

c  = tau(:);
c  = c(isfinite(c) & c>0 & c<Tbase(end));
Tg = unique(sort([Tbase; c]));
Tg = Tg([true; diff(Tg)>1e-9]);
tm = 0.5*(Tg(1:end-1)+Tg(2:end));
bp = zeros(numel(tm),1);
for n=1:numel(tm)
    k = sum(tau(:,1)<tm(n) & tau(:,2)>tm(n));
    if k==0
        bp(n) = bgr(1);
    else
        bp(n) = 0.5*(bgr(k)+bgr(k+1));
    end
end

end
