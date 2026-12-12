function G = ar_grid(P)
% Wealth grid shared by both credit regimes (Online Appendix Section 7.2)
% Uniform step db0 on [loose limit, bdense], so that the tight limit is an exact grid point.
% Above bdense the step grows geometrically, with the ratio chosen so that b(I) = bmax.
% The field names are those of build_grid.m

bmin = P.reg.blim(1);
bmid = P.reg.blim(2);
I    = P.grid.I;
Nz   = numel(P.inc.z);

% Uniform part
n1  = round((P.grid.bdense-bmin)/P.grid.db0);
db0 = (P.grid.bdense-bmin)/n1;
b1  = bmin + (0:n1)'*db0;
if min(abs(b1-bmid))>=1e-12
    error('The tight limit is not a grid point')
end
b1(abs(b1-bmid)<1e-12) = bmid;

% Geometric part
n2      = I-1-n1;
L       = P.grid.bmax-P.grid.bdense;
f       = @(g) db0*sum(g.^(1:n2))-L;
g       = fzero(f,[1+1e-9,1.5]);
b2      = P.grid.bdense + db0*cumsum(g.^(1:n2))';
b2(end) = P.grid.bmax;
b       = [b1; b2];
db      = diff(b);
if ~(all(db>0) && numel(b)==I)
    error('The wealth grid is not increasing or has the wrong size')
end

bdelta        = zeros(I,1);
bdelta(1)     = db(1)/2;
bdelta(2:I-1) = (db(1:I-2)+db(2:I-1))/2;
bdelta(I)     = db(end)/2;

G.I        = I;
G.Nz       = Nz;
G.MMu      = I*Nz;
G.bmin     = bmin;
G.bmax     = P.grid.bmax;
G.b        = b;
G.bb       = repmat(b,1,Nz);
G.dbgridf  = [db;db(end)];
G.dbgridb  = [db(1);db];
G.bdelta   = bdelta;
G.baydelta = repmat(bdelta,1,Nz);
G.ratio    = g;
G.legacy   = b<bmid-1e-12;                          % grid points below the tight limit
G.ibuy     = [0, find(G.legacy,1,'last')];          % last grid point below the operative limit, by regime

end
