function [Time,bp,tcross] = make_path(theta,b0,bT,Tbase,bgrid,scheme)
% Path family  b_t = b0 + (bT-b0)*min(max(t-a,0)/tau,1)^p,  theta = [a tau p]
% a is the announcement lead, tau the phase-in length and p the curvature
% tau = 0 is a one-step contraction at t = a (a = 0 and tau = 0: immediate contraction)
%
% scheme 'mid' (used in the searches)
%   Time = Tbase plus {a, a+tau} plus the date at which b_t crosses each wealth node in (b0,bT)
%   b_path(n) is evaluated at the midpoint of [Time(n),Time(n+1)]
%   Since b_t never crosses a grid point inside an interval, the legacy region on each
%   interval is exact and welfare is continuous in (a,tau,p)
% scheme 'right' (not used in the online appendix; commented out below)
%   Time = Tbase plus {a, a+tau}, and b_path(n) = b(Time(n+1)) (right end point)

if nargin<6
    scheme = 'mid';
end
if ~strcmp(scheme,'mid')
    error('make_path: only the scheme ''mid'' is used (the scheme ''right'' is commented out)')
end

a      = max(theta(1),0);
tau    = max(theta(2),0);
p      = max(theta(3),1e-6);
Dl     = bT-b0;
extra  = [a; a+tau];
tcross = [];

% Dates at which b_t reaches each grid point between b0 and bT
if strcmp(scheme,'mid')
    bi     = bgrid(bgrid>b0+1e-12 & bgrid<bT-1e-12);
    s      = (bi-b0)./Dl;                    % fraction of the contraction
    tcross = a + tau.*s.^(1/p);
    extra  = [extra; tcross(:)];
end

% Time grid, merging points closer than 1e-9 (zero-length intervals)
Time = unique(sort([Tbase(:); extra(:)]));
Time = Time(Time>=0 & Time<=Tbase(end));
keep = [true; diff(Time)>1e-9];
Time = Time(keep);

% Operative limit on each interval
if strcmp(scheme,'mid')
    tm = 0.5*(Time(1:end-1)+Time(2:end));
% else                                          % scheme 'right'
%     tm = Time(2:end);
end
if tau<=0
    shape = double(tm>a);
else
    shape = min(max(tm-a,0)./tau,1).^p;
end
bp = b0 + Dl*shape;
% if strcmp(scheme,'right') && tau==0           % scheme 'right'
%     bp = b0 + Dl*(tm>=a);
% end
bp = bp(:);

end
