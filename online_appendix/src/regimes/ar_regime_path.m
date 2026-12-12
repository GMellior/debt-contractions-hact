function spath = ar_regime_path(lam,dt,nT,s0,seed)
% Credit regime during each simulation step, 1 = loose and 2 = tight (Online Appendix Section 7.2)
% A switch at the end of a step happens with probability 1-exp(-lam(s)*dt)

rng(seed);
u     = rand(nT,1);
spath = zeros(nT,1);
s     = s0;
for t=1:nT
    spath(t) = s;
    if u(t)<1-exp(-lam(s)*dt)
        s = 3-s;
    end
end

end
