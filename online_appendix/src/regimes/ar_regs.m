function X = ar_regs(K,m,spec,knots)
% Regressors of the perceived law of motion (Online Appendix Section 7.2). x is the second state
%   'K'    : [1, log K]
%   'Km'   : [1, log K, x]
%   'Kmx'  : [1, log K, x, x*log K]
%   'Kpw'  : hat functions of K on the knots (piecewise linear in K)
%   'Kpwm' : [hat functions of K, x]
%   'KDhat': tensor-product hat functions on the (K, x) node grid, knots = {Kgrid, xgrid}.
%            The drifts are free at every node (the nodal rule)
% Outside the knots the hat functions are constant

K = K(:);
m = m(:);
switch spec
    case 'K'
        X = [ones(size(K)), log(K)];
    case 'Km'
        X = [ones(size(K)), log(K), m];
    case 'Kmx'
        X = [ones(size(K)), log(K), m, m.*log(K)];
    case 'Kpw'
        X = hat(K,knots);
    case 'Kpwm'
        X = [hat(K,knots), m];
    case 'KDhat'
        % Column j = iK + nK*(ix-1), the order of the aggregate nodes
        HK = hat(K,knots{1});
        HD = hat(m,knots{2});
        nK = size(HK,2);
        nD = size(HD,2);
        X  = repmat(HK,1,nD).*kron(HD,ones(1,nK));
    otherwise
        error('Unknown law of motion %s',spec)
end

end

function Phi = hat(K,knots)
knots = knots(:);
n     = numel(knots);
Kc    = min(max(K,knots(1)),knots(n));
Phi   = zeros(numel(K),n);
i     = discretize(Kc,knots);
i(Kc>=knots(n)) = n-1;
w     = (knots(i+1)-Kc)./(knots(i+1)-knots(i));
Phi(sub2ind(size(Phi),(1:numel(K))',i))   = w;
Phi(sub2ind(size(Phi),(1:numel(K))',i+1)) = 1-w;
end
