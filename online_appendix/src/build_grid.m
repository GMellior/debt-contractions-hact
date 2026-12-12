function gridd = build_grid(bmin,bmax,I,growth,anchors,Nz,exact_anchors)
% Exponential wealth grid with selected debt limits inserted as exact nodes when exact_anchors = 1
% Otherwise, simple exponential grid

j              = (0:I-1)';
q              = expm1(log1p(growth).*j)./expm1(log1p(growth).*(I-1));
b              = bmin + (bmax-bmin).*q;
b(1)           = bmin;
b(end)         = bmax;
anchors        = unique(sort(anchors(:)));       % the bT's that we want to hit
anchors        = anchors(anchors>bmin & anchors<bmax);
anchor_indices = zeros(numel(anchors),1);

for k=1:numel(anchors)
    [~,anchor_indices(k)] = min(abs(b-anchors(k)));
    % b(anchor_indices(k))  = anchors(k);
end

if exact_anchors==1
    % smoothedanchors_pol;
    saf;
end

db               = diff(b);
% Trapezoidal integration weights...
bdelta           = zeros(I,1);
bdelta(1)        = db(1)/2;
bdelta(2:I-1)    = (db(1:I-2)+db(2:I-1))/2;
bdelta(I)        = db(end)/2;
gridd.I          = I;
gridd.Nz         = Nz;
gridd.MMu        = I*Nz;
gridd.bmin       = bmin;
gridd.bmax       = bmax;
gridd.b          = b;
gridd.bb         = repmat(b,1,Nz);
gridd.dbgridf    = [db;db(end)];
gridd.dbgridb    = [db(1);db];
gridd.bdelta     = bdelta;
gridd.baydelta   = repmat(bdelta,1,Nz);
gridd.anchors    = anchors;
gridd.anchor_idx = anchor_indices;

end
