function CK = ar_check_zero_rates(P,G,SS)
% Check of the regime HJB (Online Appendix Section 7.2): with both switching rates at zero and
% capital at each regime's deterministic steady state, the regime HJB and its stationary
% distribution must reproduce the paper's steady-state solver on the same grid
% CK(s,:) = [K from the regime HJB, K from the steady-state solver, max |V difference|]

bb = G.bb(:);
CK = zeros(2,3);
for s=1:2
    Rref = SS.R0;
    if s==2
        Rref = SS.RT;
    end
    Pc          = P;
    Pc.reg.lam  = [0 0];
    Pc.agg.Kgrid = Rref.K;
    Pc.agg.mgrid = [];
    AGc         = ar_agg_grid(Pc);
    Hc          = ar_hjb(Pc,G,AGc,zeros(1,2),zeros(1,2),[]);
    g           = stat_dist(Hc,G,P,s);
    dV          = reshape(Hc.V(:,:,1,s),[],1)-Rref.V(:);
    CK(s,:)     = [bb'*g, Rref.K, max(abs(dV))];
end

end

function g = stat_dist(H,G,P,s)
% Stationary distribution of the household generator of regime s at aggregate node 1
I  = G.I;
Nz = G.Nz;
M  = I*Nz;
X  = H.X(:,:,1,s);
Y  = H.Y(:,:,1,s);
Z  = H.Z(:,:,1,s);
A  = sparse(M,M);
for iz=1:Nz
    o              = (iz-1)*I;
    A(o+(1:I),o+(1:I)) = spdiags(Y(:,iz),0,I,I) + spdiags(X(2:I,iz),-1,I,I) + spdiags([0;Z(1:I-1,iz)],1,I,I); %#ok<SPRIX>
end
A     = A + kron(P.inc.Aswitch0,speye(I));
[~,g] = solve_stationary_kfe(A,G);
end
