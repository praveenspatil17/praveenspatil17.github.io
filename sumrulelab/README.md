# SumRuleLab v0.1 (working title)

QCD sum rules with every intermediate step visible. Pure Python (sympy, mpmath).

    from sumrulelab import TwoPoint, PionLCSR
    T = TwoPoint('P')              # j = qbar Gamma Q ; 'P', 'S', 'V' or 'A'
    T.show()                       # all steps; T.show('wick'), 'pert', 'qq', 'mix', 'GG', 'sumrule' for one
    T.to_latex('derivation.tex')   # complete, compilable LaTeX
    T.to_mathematica('fB.wl')      # sum rule as Mathematica functions (not yet run in a Mathematica kernel)
    T.numerics(MQ=4.18, s0=35.6, M2=5.0, qq=-0.0206, GG=0.012, m0sq=0.8, MH=5.279)   # GeV units

`python3 tests.py --full` (from the repository root) re-derives the gluon condensate and, if `eoshep` is installed, compares with EOS.

Scope: heavy-light mesons, LO in alpha_s, OPE through dimension 5; B->pi LCSR at LO, twist 2 only.
Not for phenomenology yet: O(alpha_s), dimension 6, and twist 3 and 4 are missing, and each is or can be numerically important.
The step texts are templates; every coefficient of the two-point OPE printed in them comes from the engine.
The LCSR formula was worked out by hand and only its trace is checked by the engine.
