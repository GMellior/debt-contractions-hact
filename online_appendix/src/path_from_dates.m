function bp = path_from_dates(t,Tg,bgrid,M,b0,bT)
% Operative debt limit on each interval of the time grid Tg, given the switch-on dates
% t(1) <= ... <= t(M) of the M grid points in [b0,bT)
% Grid point i stops admitting new borrowing at t(i). On an interval where k grid points are
% switched on, the limit lies between grid points k and k+1 (their midpoint). The limit is
% evaluated at the midpoint of each interval

tm = 0.5*(Tg(1:end-1)+Tg(2:end));
bp = zeros(numel(tm),1);
for n=1:numel(tm)
    k = sum(t<tm(n));                  % grid points switched on
    if k==0
        bp(n) = b0;
    elseif k>=M
        bp(n) = bT;
    else
        bp(n) = 0.5*(bgrid(k)+bgrid(k+1));
    end
end

end
