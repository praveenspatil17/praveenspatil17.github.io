(* ::Package:: *)

(* SumRuleLab.wl, v0.2: QCD sum rules for heavy mesons, derived step by step in the Wolfram Language.
   One file, no dependencies. Load with  Get["SumRuleLab.wl"]  and try

     DeriveOPE["P"]                    currents "P", "S", "V", "A": trace, spectral density, condensates
     DeriveOPE["P"]["qq"] // TeXForm   any entry as LaTeX
     HeavyLightSumRule["P", <|"M" -> 4.481, "s0" -> 34.5, "B" -> 5.5, "mu" -> 3., "as" -> 0.2534,
        "qq" -> -0.02301, "GG" -> 0.012, "m02" -> 0.8, "rvac" -> 0.55, "MH" -> 5.2797|>]
     FixThreshold["P", inputs]         s0 for which the mass sum rule returns MH
     QuarkoniumSumRule["V", <|"M" -> 1.1938, "s0" -> 12.9, "B" -> 3.5, "mu" -> 1.5, "as" -> 0.3501, "GG" -> 0.012, "MH" -> 3.0969|>]
     LCSRFormFactors[q2, inputs]       f+, f0, fT from pion or kaon distribution amplitudes (LO, twist 2 and 3)

   Units GeV. M = MSbar mass at mu, B = Borel parameter M^2, qq = <qbar q>(mu), GG = <alpha_s G^2/pi>.
   Derived here: Dirac traces, LO spectral densities, <qbar q>, <qbar G q> and the <G^2> integrand.
   Quoted: O(alpha_s) terms and the dimension-6 term (arXiv:2011.11275, App. C). *)

BeginPackage["SumRuleLab`"];
DiracTr; DeriveOPE; GluonIntegrand; GluonTerm; HeavyLightSumRule; FixThreshold; QuarkoniumSumRule; LCSRFormFactors;
rhoPert; rhoOne; MQ; mq; s; B; qqCond; mix; GGcond; x; kk; kp; ke; pp;
Begin["`Private`"];

(* ---------- 1. Dirac traces: chains of labels. "k","p","e" are vectors, other labels are summed indices, "5" is gamma5 ---------- *)
vecQ[a_] := MemberQ[{"k", "p", "e"}, a];
dot["k", "k"] = kk; dot["k", "p"] = kp; dot["p", "k"] = kp; dot["k", "e"] = ke; dot["e", "k"] = ke;
dot["p", "p"] = pp; dot["p", "e"] = 0; dot["e", "p"] = 0; dot["e", "e"] = -1;
closest[l_] := Module[{n = Length[l], best = {}, i, j, d},
   Do[Do[If[l[[i]] === l[[j]], d = Min[j - i, n - (j - i)]; If[best === {} || d < best[[1]], best = {d, i, j}]], {j, i + 1, n}], {i, 1, n - 1}]; best];
DiracTr[{}] = 4;
DiracTr[l_List] := DiracTr[l] = If[OddQ[Length[l]], 0, reduce[l, closest[l]]];
reduce[l_, {}] := Expand[Total[Table[(-1)^j dot[l[[1]], l[[j]]] DiracTr[Delete[Rest[l], j - 1]], {j, 2, Length[l]}]]];   (* all labels distinct *)
reduce[l_, {d_, a_, b_}] := Module[{ch = If[b - a == d, RotateLeft[l, a - 1], RotateLeft[l, b - 1]], h, y, rest},
    h = ch[[1]];                                                                   (* the pair sits at positions 1 and d+1 *)
    If[d == 1, Expand[If[vecQ[h], dot[h, h], 4] DiracTr[Drop[ch, 2]]],
     y = ch[[d]]; rest = Join[Take[ch, d - 1], Drop[ch, d + 1]];                   (* ... y h ... = 2 y.h - ... h y ... *)
     Expand[-DiracTr[Join[Take[ch, d - 1], {h, y}, Drop[ch, d + 1]]] +
       2 Which[vecQ[h] && vecQ[y], dot[h, y] DiracTr[rest], vecQ[h], DiracTr[rest /. y -> h], True, DiracTr[rest /. h -> y]]]]];

(* linear combinations of chains: {{coefficient, chain}, ...} *)
mul[a_, b_] := Flatten[Table[{Expand[i[[1]] j[[1]]], Join[i[[2]], j[[2]]]}, {i, a}, {j, b}], 1];
mul[a_, b_, c__] := mul[mul[a, b], c];
sc[c_, a_] := Map[{Expand[c #[[1]]], #[[2]]} &, a];
g[a_] := {{1, {a}}};
sig[a_, b_] := {{I/2, {a, b}}, {-I/2, {b, a}}};
tr1[{c_, l_}] := Module[{pos = Flatten[Position[l, "5"]]}, If[pos === {}, c DiracTr[l], c (-1)^(pos[[2]] - pos[[1]] - 1) DiracTr[DeleteCases[l, "5"]]]];
trace[a_] := Expand[Total[Map[tr1, a]]];
propk = {{MQ, {}}, {1, {"k"}}}; propl = {{mq, {}}, {1, {"k"}}, {-1, {"p"}}}; propp = {{MQ, {}}, {1, {"p"}}};
cur["P"] = {sc[I, g["5"]], sc[I, g["5"]]}; cur["S"] = {{{1, {}}}, {{1, {}}}};
cur["V"] = {g["e"], g["e"]}; cur["A"] = {{{1, {"e", "5"}}}, {{1, {"e", "5"}}}};
pref["P"] = (MQ + mq)^2; pref["S"] = (MQ - mq)^2; pref["V"] = 1; pref["A"] = 1;

(* ---------- 2. Borel transform of num(p^2)/(p^2-M^2)^n:  1/(s-p^2)^j -> Exp[-s/B]/((j-1)! B^(j-1)) ---------- *)
borelRational[num_, n_] := Module[{c = CoefficientList[Expand[num /. pp -> MQ^2 - t], t]},
   Factor[Total[Table[If[n - j + 1 > 0, (-1)^n c[[j]]/((n - j)! B^(n - j)), 0], {j, 1, Length[c]}]]] Exp[-MQ^2/B]];

(* ---------- 3. The operator product expansion ---------- *)
DeriveOPE[J_String] := DeriveOPE[J] = Module[{G, Gb, nn, lam, cut, rho, q0, q1, m1, m2},
    {G, Gb} = cur[J];
    nn = trace[mul[G, propk, Gb, propl]];
    lam = (s - (MQ + mq)^2) (s - (MQ - mq)^2);
    cut = (nn /. ke -> 0) + Coefficient[nn, ke, 2] lam/(12 s);                       (* two-body cut, <(k.e)^2> = lam/12s *)
    cut = cut /. {kk -> MQ^2, kp -> (s + MQ^2 - mq^2)/2, pp -> s};
    rho = pref[J] Factor[Expand[-3 cut/(16 Pi^2)]] Sqrt[lam]/s;
    q0 = borelRational[-trace[mul[G, propp, Gb]]/4, 1];                              (* <qbar q> *)
    q1 = borelRational[mq trace[mul[G, propp, g["n"], propp, Gb, g["n"]]]/16, 2];    (* <qbar q>, linear in mq *)
    m1 = borelRational[trace[mul[G, propp, g["n"], propp, g["n"], propp, Gb]]/32, 3];   (* x^2 term of the nonlocal condensate *)
    m2 = borelRational[I trace[mul[G, propp, g["a"], propp, g["b"], propp, Gb, sig["b", "a"]]]/96, 3]; (* gluon from the heavy line *)
    <|"trace" -> nn, "rho" -> rho, "qq" -> pref[J] (q0 + q1) qqCond, "mix" -> Factor[m1 + m2] mix (pref[J] /. mq -> 0), "mixNonlocal" -> m1, "mixEmission" -> m2,
     "GG" -> If[MemberQ[{"P", "S"}, J], 1, -1]/12 Exp[-MQ^2/B] GGcond (pref[J] /. mq -> 0)|>];
rhoPert[J_, sv_?NumericQ, M_?NumericQ, m_?NumericQ] := Module[{e = DeriveOPE[J]["rho"]}, N[e /. {s -> sv, MQ -> M, mq -> m}]];

(* ---------- 4. <G^2>: three background-field diagrams, exact in both masses, as an integrand in x ---------- *)
two[P_, {a_, b_, c_, d_}] := sc[-I, Join[mul[P, g[a], P, g[b], P, g[c], P, g[d], P], mul[P, g[a], P, g[c], P, g[b], P, g[d], P], mul[P, g[a], P, g[c], P, g[d], P, g[b], P]]];
one[P_, a_, b_] := mul[P, g[a], P, g[b], P];
dfac[n_] := If[n <= 0, 1, n dfac[n - 2]];
monomials[c_, {}] := {{{}, c}};
monomials[poly_, {v_, r___}] := Module[{c = CoefficientList[poly, v]}, Flatten[Table[If[c[[i]] === 0, {}, Map[{Prepend[#[[1]], i - 1], #[[2]]} &, monomials[c[[i]], {r}]]], {i, 1, Length[c]}], 1]];
loopBorel[num_, a_, b_] := Module[{n = a + b, y = 1 - x, A = x MQ^2 + (1 - x) mq^2, rules, acc = 0, ekk, ekp, eke, epp, c, w, h, r, np, avg, pw, co, q, u, v, z, j},
   rules = monomials[num, {kk, kp, ke, pp}];
   Do[{ekk, ekp, eke, epp} = rl[[1]]; c = rl[[2]];
    Do[w = ekk - u - v;
     Do[np = v + z;
      If[EvenQ[np] && EvenQ[eke], h = (np + eke)/2; r = u + h;
       avg = dfac[np - 1] dfac[eke - 1] (-1)^(eke/2)/Apply[Times, Table[4 + 2 i, {i, 0, h - 1}]]; pw = w + ekp - z + np/2 + epp;
       co = c ekk!/(u! v! w!) Binomial[ekp, z] 2^v y^(v + 2 w + ekp - z) avg; q = n - r - 2;
       Do[If[q - j >= 1, acc += (-1)^(n - r) (r + 1)! (q - 1)!/((a - 1)! (b - 1)!) x^(a - 1) y^(b - 1) co Binomial[pw, j] (-1)^j A^(pw - j)/(x y)^(pw + q - j)/((q - j - 1)! B^(q - j - 1))], {j, 0, pw}]],
      {z, 0, ekp}], {u, 0, ekk}, {v, 0, ekk - u}], {rl, rules}]; acc];
GluonIntegrand[J_String] := GluonIntegrand[J] = Module[{G, Gb, t = 0, ix, sg}, {G, Gb} = cur[J];
    Do[{sg, ix} = z;
     t += sg loopBorel[trace[sc[I, mul[G, two[propk, ix], Gb, propl]]], 5, 1];
     t += sg loopBorel[trace[sc[I, mul[G, propk, Gb, two[propl, ix]]]], 1, 5];
     t += sg loopBorel[trace[mul[G, one[propk, ix[[1]], ix[[2]]], Gb, one[propl, ix[[3]], ix[[4]]]]], 3, 3],
     {z, {{1, {"a", "b", "a", "b"}}, {-1, {"a", "b", "b", "a"}}}}]; t/384];
GluonTerm[J_, M_?NumericQ, m_?NumericQ, Bv_?NumericQ] := Module[{e = GluonIntegrand[J] /. {MQ -> M, mq -> m, B -> Bv}, z}, 
   NIntegrate[Evaluate[(e /. x -> z) Exp[-(M^2/(1 - z) + m^2/z)/Bv]], {z, 0.0001, 0.9999}]];

(* ---------- 5. O(alpha_s): MSbar mass, massless light quark ---------- *)
CF = 4/3;
rhoOne[J_, sv_, M_, mu_] := Module[{z = M^2/sv, L = Log[mu^2/M^2], d},
   d = 2 PolyLog[2, z] + Log[z] Log[1 - z];
   If[MemberQ[{"P", "S"}, J],
    3 CF/(16 Pi^3) M^2 sv (1 - z) (9/2 (1 - z) + 2 (1 - z) d + (3 - z) (1 - 2 z) Log[z] - (1 - z) (5 - 2 z) Log[1 - z] + (1 - 3 z) (3 L + 4)),
    3 CF/(16 Pi^3) sv (1 - 5/2 z + 2/3 z^2 + 5/6 z^3 + 2/3 (1 - z)^2 (2 + z) d - z/3 (5 + 4 z - 5 z^2) Log[z] - (1 - z)^2 (4 + 5 z) Log[1 - z]/3 - z (1 - z^2) (3 L + 4))]];
(* Gamma[0,z] = ExpIntegralE[1,z] ;  z Exp[z] Gamma[-1,z] = 1 - z Exp[z] ExpIntegralE[1,z] *)
qqFactor[J_, z_, L_, as_] := If[MemberQ[{"P", "S"}, J], 1 - as CF/(2 Pi) ((3 L + 4) z - 7 - 3 L + 3 ExpIntegralE[1, z] Exp[z]), 1 + as CF/(2 Pi) (1 - (3 L + 4) z + 1 - z Exp[z] ExpIntegralE[1, z])];

(* ---------- 6. Heavy-light sum rule: f_H and M_H ---------- *)
piHL[J_, T_?NumericQ, in_] := Module[{M = in["M"], as = in["as"], q = in["qq"], z, L, E0, ch = If[MemberQ[{"P", "V"}, J], 1, -1], ps = MemberQ[{"P", "S"}, J], pert, pf, y, r0},
   z = M^2 T; L = Log[in["mu"]^2/M^2]; E0 = Exp[-z]; pf = If[ps, M^2, 1] E0;
   r0 = DeriveOPE[J]["rho"] /. {mq -> 0, MQ -> M};
   pert = NIntegrate[((r0 /. s -> y) + as rhoOne[J, y, M, in["mu"]]) Exp[-y T], {y, M^2 (1 + 10.^-9), in["s0"]}];
   pert - pf ch M q qqFactor[J, z, L, as] + If[ps, 1, -1] pf in["GG"]/12 +
    pf ch in["m02"] q If[ps, -M T/2 (1 - z/2), M z T/4] - pf Pi in["rvac"] as q^2 T If[ps, 16/27 (1 - z/4 - z^2/12), 32/81 (1 + z - z^2/8)]];
finish[P_, dP_, J_, in_] := Module[{mh = Sqrt[dP/P], mm, n = If[MemberQ[{"P", "S"}, J], 4, 2]}, mm = If[NumericQ[in["MH"]], in["MH"], mh]; <|"f" -> Sqrt[P Exp[mm^2/in["B"]]/mm^n], "M" -> mh|>];
HeavyLightSumRule[J_String, in_] := Module[{T = 1./in["B"], h}, h = 0.001 T; finish[piHL[J, T, in], (piHL[J, T - h, in] - piHL[J, T + h, in])/(2 h), J, in]];
FixThreshold[J_String, in_] := Module[{lo = (in["MH"] + 0.1)^2, hi = (in["MH"] + 2.)^2, c}, Do[c = (lo + hi)/2; If[HeavyLightSumRule[J, Append[in, "s0" -> c]]["M"] < in["MH"], lo = c, hi = c], {25}]; (lo + hi)/2];

(* ---------- 7. Quarkonium, equal masses, "P" and "V": O(alpha_s) with exact masses, pole masses converted to MSbar ---------- *)
deltaV[v_] := Module[{p = (1 - v)/(1 + v), l}, l = 2 Log[1 - p] + Log[1 + p];
   ((1 + v^2) (3 - v^2)/2 (2 PolyLog[2, p] + PolyLog[2, p^2] + Log[p] l) - v (3 - v^2) l - (1 - v) (33 - 39 v - 17 v^2 + 7 v^3)/16 Log[p] + 3 v (5 - 3 v^2)/8)/(v (3 - v^2)/2)];
deltaP[v_] := Module[{l = Log[(1 + v)/(1 - v)], a}, a = (1 + v^2) (4 PolyLog[2, (1 - v)/(1 + v)] + 2 PolyLog[2, -(1 - v)/(1 + v)] - 3 l Log[2/(1 + v)] - 2 l Log[v]) - 3 v Log[4/(1 - v^2)] - 4 v Log[v];
   a/v + (19 + 2 v^2 + 3 v^4) l/(16 v) + 3/8 (7 - v^2)];
rhoQQ["V", sv_, M_, v_] := sv v (3 - v^2)/(8 Pi^2); rhoQQ["P", sv_, M_, v_] := 3 M^2 sv v/(2 Pi^2);
int0[J_, M_?NumericQ, T_, s0_, f_] := Module[{v, sv}, NIntegrate[Evaluate[sv = 4 M^2/(1 - v^2); rhoQQ[J, sv, M, v] f[v] Exp[-sv T] 2 v sv^2/(4 M^2)], {v, 0.000001, Sqrt[1 - 4 M^2/s0]}]];
unit[v_] := 1; delta["V"] = deltaV; delta["P"] = deltaP;
piQQ[J_, T_?NumericQ, in_] := Module[{M = in["M"], as = in["as"], h = 0.001, s0 = in["s0"]},
   int0[J, M, T, s0, unit] + as CF/Pi int0[J, M, T, s0, delta[J]] + as CF/(4 Pi) (4 + 3 Log[in["mu"]^2/M^2]) (int0[J, M (1 + h), T, s0, unit] - int0[J, M (1 - h), T, s0, unit])/(2 h) +
    If[J === "P", 4 M^2, 1] in["GG"] GluonTerm[J, M, M, 1/T]];
QuarkoniumSumRule[J_String, in_] := Module[{T = 1./in["B"], h}, h = 0.001 T; finish[piQQ[J, T, in], (piQQ[J, T - h, in] - piQQ[J, T + h, in])/(2 h), J, in]];

(* ---------- 8. Light-cone sum rules, LO, twist 2 and 3. inputs: M, mH, fH, mP, fP, muP, a1, a2, a4 (at mu), s0, B ---------- *)
LCSRFormFactors[q2_?NumericQ, in_] := Module[{M = in["M"], mH = in["mH"], k = in["mP"]^2, s0 = in["s0"], b, u0, su, phi, nn, r, w, u, fp, fs, fT},
   b = s0 - q2 - k; u0 = If[k > 0, (-b + Sqrt[b^2 + 4 k (M^2 - q2)])/(2 k), (M^2 - q2)/(s0 - q2)];
   phi = 6 u (1 - u) (1 + in["a1"] 3 (2 u - 1) + in["a2"] 3/2 (5 (2 u - 1)^2 - 1) + in["a4"] 15/8 (21 (2 u - 1)^4 - 14 (2 u - 1)^2 + 1));
   w = Exp[(mH^2 - (M^2 - q2 (1 - u))/u - (1 - u) k)/in["B"]]; r = in["muP"]/M; nn = M^2 in["fP"]/(2 mH^2 in["fH"]);
   fp = nn NIntegrate[Evaluate[w (phi/u + r (1 + (12 (1 - u) - (M^2 + q2)/(M^2 - q2) 6 (1 - 2 u))/6))], {u, u0, 1}];
   fs = 2 nn NIntegrate[Evaluate[w r (1/u + (1 - 2 u)/u)], {u, u0, 1}];
   fT = nn (mH + in["mP"])/M NIntegrate[Evaluate[w (phi/u - r M^2/(3 (M^2 - q2)) 6 (1 - 2 u))], {u, u0, 1}];
   <|"f+" -> fp, "f0" -> fp + q2/(mH^2 - k) (fs - fp), "fT" -> fT|>];

End[];
EndPackage[];
