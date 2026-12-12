function [W,names] = ar_moment_weights(G)
% Linear moments x = W'g of the node masses g (b fastest, then z) (Online Appendix Section 7.2)
%   m      : mass strictly below the tight limit -0.5
%   debt   : aggregate household debt, -sum min(b,0) g
%   at_m1  : mass at the loose limit -1
%   m_int  : mass strictly between -1 and -0.5
%   at_lim : mass at the tight limit -0.5

I     = G.I;
Nz    = G.Nz;
b     = G.b;
ilim  = G.ibuy(2)+1;
e     = @(v) repmat(v(:),Nz,1);
names = {'m','debt','at_m1','m_int','at_lim'};
W     = [e(G.legacy), e(-min(b,0)), e((1:I)'==1), e((1:I)'>1 & (1:I)'<ilim), e((1:I)'==ilim)];

end
