function [g,massnodes,residual] = solve_stationary_kfe(A,gridd)

MMu        = gridd.MMu;
AT         = A';
rhs        = zeros(MMu,1);       % Replace one equation by the normalization condition
AT(1,:)    = ones(1,MMu);
rhs(1)     = 1;
massnodes  = AT\rhs;

if any(~isfinite(massnodes))
    error('The stationary KFE returned non-finite probability masses')
end
if min(massnodes)<-1e-9
    warning('The stationary KFE has negative mass as low as %.3e.',min(massnodes))
end

massnodes  = max(massnodes,0);
massnodes  = massnodes./sum(massnodes);
g          = reshape(massnodes,gridd.I,gridd.Nz)./gridd.baydelta;
residual   = norm(A'*massnodes,inf);

end
