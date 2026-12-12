function tau = crossing_dates(tm,ell,bgr,dl)
% Dates at which a path of the debt limit crosses the grid points (Online Appendix Section 7.1)
% ell : the limit at the interval midpoints tm (linear between them, constant before tm(1))
% bgr : wealth grid. A grid point is below the limit when the limit exceeds it by more than dl
%
% tau : one row for each grid point i with b_i + dl < max(ell). Column 1: the date at which grid
%       point i falls below the limit. Column 2: the date at which it is above the limit again
%       (Inf if never)

J = find(bgr+dl<max(ell),1,'last');
if isempty(J)
    tau = zeros(0,2);
    return
end

tau = inf(J,2);
for i=1:J
    g = ell-(bgr(i)+dl);
    if g(1)>0
        on = 0;
        j0 = 1;
    else
        j = find(g(1:end-1)<=0 & g(2:end)>0,1);
        if isempty(j)
            tau(i,:) = [Inf Inf];
            continue
        end
        on = tm(j) + (tm(j+1)-tm(j))*(-g(j))/(g(j+1)-g(j));
        j0 = j+1;
    end
    j = j0-1+find(g(j0:end-1)>0 & g(j0+1:end)<=0,1);
    if ~isempty(j)
        off = tm(j) + (tm(j+1)-tm(j))*g(j)/(g(j)-g(j+1));
    else
        off = Inf;
    end
    tau(i,:) = [on off];
end

end
