function SS = ar_steady_states(P,G,ss_file,resume)
% Deterministic steady states of the loose and tight regimes on the regime wealth grid
% (Online Appendix Section 7.2)
%   loose: b >= -1;  tight: b >= -0.5, with S >= stil below -0.5

if resume && isfile(ss_file)
    L  = load(ss_file,'SS');
    SS = L.SS;
    return
end
SS.R0 = solve_steady_state(G,P.inc,P.par,P.ssnum,P.reg.blim(1),0,"GE",[],[],[],false);
SS.RT = solve_steady_state(G,P.inc,P.par,P.ssnum,P.reg.blim(2),P.reg.stil,"GE",SS.R0.r,[],[],false);
save(ss_file,'SS');

end
