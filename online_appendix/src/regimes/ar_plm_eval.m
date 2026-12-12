function [Kd,md] = ar_plm_eval(plm,K,m,s)
% Perceived drifts of K and x at the points (K, x) in regime s (Online Appendix Section 7.2)
% s is a scalar or a vector with one regime per point

if ~isfield(plm,'knots')
    plm.knots = [];
end
X = ar_regs(K,m,plm.spec,plm.knots);
if isscalar(s)
    Kd = X*plm.bK(:,s);
    md = X*plm.bm(:,s);
else
    s  = s(:);
    Kd = sum(X.*plm.bK(:,s)',2);
    md = sum(X.*plm.bm(:,s)',2);
end

end
