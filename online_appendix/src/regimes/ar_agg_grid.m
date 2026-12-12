function AG = ar_agg_grid(P)
% Tensor grid of the aggregate states (K, x) (Online Appendix Section 7.2)
% With P.agg.mgrid empty the grid is K only. Node j = iK + nK*(ix-1)

AG.Kgrid = P.agg.Kgrid(:);
AG.nK    = numel(AG.Kgrid);
if isempty(P.agg.mgrid)
    AG.mgrid = NaN;
    AG.nm    = 1;
else
    AG.mgrid = P.agg.mgrid(:);
    AG.nm    = numel(AG.mgrid);
end
AG.NA    = AG.nK*AG.nm;
[iK,im]  = ndgrid(1:AG.nK,1:AG.nm);
AG.iK    = iK(:);
AG.im    = im(:);
AG.Knode = AG.Kgrid(AG.iK);
AG.mnode = AG.mgrid(AG.im);
AG.spec  = P.agg.spec;

end
