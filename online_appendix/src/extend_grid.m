function gE = extend_grid(g,bext)
% Wealth grid extended below its first point down to bext (Online Appendix Section 7.1)
% The new points have the spacing of the original grid at its first point

b    = g.b(:);
h    = b(2)-b(1);
n    = ceil((b(1)-bext)/h);
bnew = [b(1)-h*(n:-1:1)'; b];
I    = numel(bnew);
Nz   = g.Nz;
db   = diff(bnew);

bdelta        = zeros(I,1);
bdelta(1)     = db(1)/2;
bdelta(2:I-1) = (db(1:I-2)+db(2:I-1))/2;
bdelta(I)     = db(end)/2;

gE = struct('I',I,'Nz',Nz,'MMu',I*Nz,'bmin',bnew(1),'bmax',bnew(end),'b',bnew,'bb',repmat(bnew,1,Nz), ...
            'dbgridf',[db;db(end)],'dbgridb',[db(1);db],'bdelta',bdelta,'baydelta',repmat(bdelta,1,Nz), ...
            'anchors',[],'anchor_idx',[]);

end
