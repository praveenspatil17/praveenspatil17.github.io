"""python3 tests.py [--full]   (--full re-derives C_GG for all currents, about 2 min; EOS checks run if eoshep is installed)"""
import sys, warnings; warnings.filterwarnings('ignore')
import mpmath as mp, sympy as sp
from sumrulelab import TwoPoint, PionLCSR
from sumrulelab.engine import Ms, ms, B, s, one, g, slash, M, m, R, i_, tr
from sumrulelab.twopoint import qqS
ok = lambda n, c, x='': (print(('PASS ' if c else 'FAIL ')+n, x), bool(c))[1]
T = {c: TwoPoint(c) for c in 'PSVA'}; E = sp.exp(-Ms**2/B); Z = lambda e: sp.simplify(e) == 0; r = []
# literature (standard LO heavy-light sum rules for f_P, f_V)
r.append(ok('rho_P', Z(T['P'].rho0-3*Ms**2*(s-Ms**2)**2/(8*sp.pi**2*s))))
r.append(ok('rho_V', Z(T['V'].rho0-(s-Ms**2)**2*(2+Ms**2/s)/(8*sp.pi**2*s))))
r.append(ok('mixed P', Z(T['P'].C_mix+Ms*E/(2*B)*(1-Ms**2/(2*B)))))
r.append(ok('mixed V', Z(T['V'].C_mix-Ms**3*E/(4*B**2))))
# chirality: P<->S and V<->A differ by the sign of chirally odd terms at m_q=0
for a,b in ('PS','VA'):
    r.append(ok(f'chirality {a}/{b}', Z(T[a].rho0-T[b].rho0) and Z(T[a].C_qq0+T[b].C_qq0) and Z(T[a].C_mix+T[b].C_mix) and T[a].C_GG==T[b].C_GG))
# heavy-quark spin symmetry: s=M^2+2 M w, B=2 M L, M->oo : Pi_P/M^2 -> Pi_V
w, Lm = sp.symbols('w L', positive=True); lim = lambda e: sp.limit(e, Ms, sp.oo)
r.append(ok('HQ spin symmetry rho', Z(lim((T['P'].rho0/Ms**2-T['V'].rho0).subs(s,Ms**2+2*Ms*w)))))
r.append(ok('HQ spin symmetry mixed', Z(lim(((T['P'].C_mix-T['V'].C_mix)/E/Ms).subs(B,2*Ms*Lm)))))
# twist-2 trace of the B->pi LCSR: Tr[nslash (kslash+M) g5 pslash g5] = -4 M n.p
from sumrulelab.engine import np1
r.append(ok('LCSR twist-2 trace', (g('n_')*slash(M,[('k',1)])*g('5','p','5')).trace() == -4*M*np1))
# Mathematica export: parse back and compare numerically
from sympy.parsing.mathematica import parse_mathematica
txt = T['P'].to_mathematica(); body = txt.split('rho[s_, MQ_] := ')[1].split(';')[0]
v = parse_mathematica(body).subs({sp.Symbol('s'):30,sp.Symbol('MQ'):4}); r.append(ok('Mathematica export parses back', abs(sp.N(v-T['P'].rho0.subs({s:30,Ms:4})))<1e-12))
if '--full' in sys.argv:
    for c in 'PSVA':
        x = T[c].gg_coefficient(); t = {'P':1,'S':1,'V':-1,'A':-1}[c]
        r.append(ok(f'C_GG {c}', all(abs(12*y-t)<1e-10 for y in x), [mp.nstr(12*y,14) for y in x]))
try:
    import eos
    p = eos.Parameters.Defaults(); K = eos.Kinematics; O = eos.Options; q = lambda n: p[n].evaluate()
    p['QCD::alpha_s(MZ)'].set(1e-9); qq = -q('decay-constant::pi')**2*q('mass::pi^+')**2/2/(q('mass::u(2GeV)')+q('mass::d(2GeV)'))
    mine = T['P'].numerics(q('mass::b(MSbar)'), 35.6, 5.0, qq, q('QCD::cond_GG'), q('QCD::m_0^2'), MH=q('mass::B_u'))
    fe = eos.Observable.make('B->pi::f_B@DKMMO2008',p,K(),O(**{'decay-constant':'sum-rule'})).evaluate(); me = eos.Observable.make('B->pi::M_B(SVZ)@DKMMO2008',p,K(),O()).evaluate()
    r.append(ok('EOS f_B, alpha_s->0', abs(mine['f_H']/fe-1)<1e-5, (mp.nstr(mine['f_H'],9), fe))); r.append(ok('EOS M_B, alpha_s->0', abs(mine['M_H']/me-1)<1e-5, (mp.nstr(mine['M_H'],9), me)))
    par = dict(mb=q('mass::b(MSbar)'), mB=q('mass::B_u'), fB=q('decay-constant::B_u'), fpi=q('decay-constant::pi'), s0=35.75, M2=16.); L = PionLCSR(q('pi::a2@1GeV'), q('pi::a4@1GeV'))
    for n in ('pi::f3@1GeV','pi::omega3@1GeV','pi::omega4@1GeV','pi::delta4@1GeV'): p[n].set(0.)      # switch off twist 4 and 3-particle
    for n in ('mass::u(2GeV)','mass::d(2GeV)'): p[n].set(q(n)*1e8)                                      # mu_pi -> 0: no twist 3
    for q2 in (0.,5.,10.):
        e = eos.Observable.make('B->pi::f_+(q2)',p,K(q2=q2),O(**{'form-factors':'DKMMO2008','rescale-borel':'0'})).evaluate(); x = L.fplus(q2,**par)
        r.append(ok(f'EOS twist-2 LCSR q2={q2}', abs(x/e-1)<1e-3, (mp.nstr(x,7), round(e,7), 'rel', mp.nstr(x/e-1,2))))
except ImportError: print('SKIP EOS comparison (pip install eoshep)')
print(f'{sum(r)}/{len(r)} passed'); sys.exit(0 if all(r) else 1)
