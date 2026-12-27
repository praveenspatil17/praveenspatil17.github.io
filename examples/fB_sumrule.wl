(* SumRuleLab: j = qbar Gamma Q, current P; LO, D<=5, m_q=0 *)
rho[s_, MQ_] := (3/8)*MQ^2*(-MQ^2 + s)^2/(Pi^2*s);
cond[M2_, MQ_, qq_, GG_, m02_] := MQ^2*((1/12)*GG*Exp[-MQ^2/M2] - MQ*qq*Exp[-MQ^2/M2] - 1/4*MQ*m02*qq*(2*M2 - MQ^2)*Exp[-MQ^2/M2]/M2^2);
piHat[M2_?NumericQ, s0_?NumericQ, MQ_?NumericQ, qq_, GG_, m02_] := NIntegrate[rho[s, MQ] Exp[-s/M2], {s, MQ^2, s0}] + cond[M2, MQ, qq, GG, m02];
dPi[M2_?NumericQ, s0_?NumericQ, MQ_?NumericQ, qq_, GG_, m02_] := NIntegrate[-s rho[s, MQ] Exp[-s/M2], {s, MQ^2, s0}] + Module[{t}, D[cond[1/t, MQ, qq, GG, m02], t] /. t -> 1/M2];
massH[a__] := Sqrt[-dPi[a]/piHat[a]];
fH[mH_, M2_, a__] := Sqrt[piHat[M2, a] Exp[mH^2/M2]/mH^4];
