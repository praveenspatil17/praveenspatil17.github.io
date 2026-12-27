# SumRuleLab v0.2 (working title)

QCD sum rules with every intermediate step visible. Pure Python (sympy, mpmath). Units: GeV.

    from sumrulelab import TwoPoint, Channel, LCSR

    T = TwoPoint('P')                      # j = qbar Gamma Q ; 'P', 'S', 'V' or 'A'
    T.show()                               # the derivation, step by step ; T.show('GG') for one step
    T.to_latex('derivation.tex')

    C = Channel('b', 's', 'P')             # heavy quark, second quark (u, s, c, b), current
    C.result(MH=5.3669, M2=5.5, mu=3.0)    # s0 fitted to the mass, then f_H, at O(alpha_s)
    C.budget(5.3669, 5.5, 3.0, (4.5, 6.5), (3.0, 5.0))   # with the error budget

    LCSR('B->pi').ff(5.0)                  # f_+, f_0, f_T at q^2 = 5 (leading order, twist 2 and 3)

`examples/SumRuleLab.wl` is a self-contained Mathematica version of the derivation and of the main sum rules.

Scope of the two-point sum rules: D, D_s, B, B_s, B_c, charmonium and bottomonium, for 0-, 1-, 0+ and 1+ currents.
Exact quark masses at leading order and O(alpha_s); condensates through dimension 6 for heavy-light mesons.
Not included: O(alpha_s^2), O(alpha_s) corrections to <G^2> and <qbar G q>, Coulomb resummation.
