"""Heavy-light two-point SVZ sum rules, currents j = qbar Gamma Q with Gamma = i g5 (P), 1 (S), g_mu (V), g_mu g5 (A).
Derivation at LO through dimension 5; the O(alpha_s) and dimension-6 steps are quoted and checked (see _sumrules/verify). Numerics at O(alpha_s): channels.py. Conventions: D = d - i g A, <qbar g sigma.G q> = m0^2 <qbar q>, m0^2 > 0."""
import mpmath as mp
from .engine import *
from .steps import Step, show, document
Nc = 3
qqS, GGS, m02 = sp.symbols('qq GG m02', real=True)
# C_GG * exp(M^2/B): numerical m_q -> 0 limit of the three diagrams, rationalised; re-derived by gg_coefficient()
GG_CACHE = {'P': sp.Rational(1,12), 'S': sp.Rational(1,12), 'V': -sp.Rational(1,12), 'A': -sp.Rational(1,12)}
GAMMA = {'P': r'i\gamma_5', 'S': r'\mathbf 1', 'V': r'\gamma_\mu', 'A': r'\gamma_\mu\gamma_5'}
HAD = {'P': (r'(M_Q+m_q)\langle0|\bar q\,i\gamma_5Q|H\rangle=f_HM_H^2', 4), 'S': (r'(M_Q-m_q)\langle0|\bar qQ|H\rangle=f_HM_H^2', 4),
       'V': (r'\langle0|\bar q\gamma_\mu Q|H\rangle=f_HM_H\,\epsilon_\mu', 2), 'A': (r'\langle0|\bar q\gamma_\mu\gamma_5Q|H\rangle=f_HM_H\,\epsilon_\mu', 2)}

class TwoPoint:
    def __init__(self, current='P'):
        if current not in CUR: raise ValueError("current must be one of P, S, V, A")
        self.c = current; self.G, self.Gb = CUR[current]; self._derive()

    # ---- OPE -----------------------------------------------------------------------------------------------------
    def _derive(self):
        c, G, Gb = self.c, self.G, self.Gb
        self.pref = {'P': (Ms+ms)**2, 'S': (Ms-ms)**2}.get(c, sp.Integer(1))
        # perturbative: rho = -(Nc/16pi^2) sqrt(lam)/s <Tr>_{two-body cut}
        self.trace = (G*slash(M,[('k',1)])*Gb*slash(m,[('k',1),('p',-1)])).trace()
        lam = (s-(Ms+ms)**2)*(s-(Ms-ms)**2)
        e = sp.Poly(self.trace.as_expr(), sp.Symbol('ke')); val = 0
        for (j,), co in e.terms(): val += co*{0:1, 2:lam/(12*s)}[j]          # <(k.e)^2> = |k|^2/3
        val = val.subs({sp.Symbol('kk'):Ms**2, sp.Symbol('kp'):(s+Ms**2-ms**2)/2, sp.Symbol('pp'):s, sp.Symbol('M'):Ms, sp.Symbol('m'):ms})
        core = sp.factor(sp.expand(-Nc*val/(16*sp.pi**2)))
        self.rho = self.pref*core*sp.sqrt(lam)/s
        self.rho0 = sp.factor((self.pref*core).subs(ms,0)*(s-Ms**2)/s)
        X = slash(M,[('p',1)])
        self.C_qq0 = borel_rational(to_sym((G*X*Gb).trace()*R(-1))/4, 1)
        self.C_qq1 = borel_rational(to_sym((G*X*g('n')*X*Gb*g('n')).trace()*m)/16, 2)
        self.C_mix_nonlocal = borel_rational(to_sym((G*X*g('n')*X*g('n')*X*Gb).trace())/32, 3)
        self.C_mix_gluon = borel_rational(to_sym((G*X*g('a')*X*g('b')*X*Gb*sig('b','a')).trace()*i_)/96, 3)
        self.C_mix = sp.factor(self.C_mix_nonlocal + self.C_mix_gluon)
        self.C_GG = GG_CACHE[c]*sp.exp(-Ms**2/B)

    def gg_diagrams(self):
        """Integrands of the three <GG> diagrams, exact in m_q."""
        G, Gb = self.G, self.Gb; NQ = slash(M,[('k',1)]); Nq = slash(m,[('k',1),('p',-1)]); out = {}
        def add(name, ch, a, b):
            for q, v in loop_borel(ch.trace(), a, b).items():
                out.setdefault(name,{}); out[name][q] = out[name].get(q,0)+v
        for sg,(a,b,c,d) in ((1,('a','b','a','b')),(-1,('a','b','b','a'))):   # <G_ba G_dc> ~ g_bd g_ac - g_bc g_ad
            h, n = two_gluon(NQ,a,b,c,d); add('heavy', G*h*Gb*Nq*i_*R(sg), n, 1)
            l, n = two_gluon(Nq,a,b,c,d); add('light', G*(NQ*i_)*Gb*l*R(sg), 1, n)
            add('mixed', G*(NQ*g(a)*NQ*g(b)*NQ)*Gb*(Nq*g(c)*Nq*g(d)*Nq)*R(sg), 3, 3)
        return out, sp.Rational(1,384)                                        # (1/4)(4/96)(4 pi^2)/(16 pi^2)

    def gg_coefficient(self, points=((1,1),(2,3),(3,2)), dps=40):
        """lim_{m_q->0}[C_GG(m_q) + C_qq(m_q)/(12 m_q)] e^{M^2/B}: removes the IR piece that belongs to <qbar q>."""
        with mp.workdps(dps):
            dg, pf = self.gg_diagrams(); tot = {}
            for d in dg.values():
                for q, v in d.items(): tot[q] = tot.get(q,0)+v
            f = {q: sp.lambdify((x,Ms,ms), sp.factor(v), 'mpmath') for q, v in tot.items()}
            cq = sp.lambdify((Ms,ms,B), self.C_qq0+self.C_qq1, 'mpmath'); res = []
            for M_, B_ in points:
                M_, B_ = mp.mpf(M_), mp.mpf(B_)
                def C(t):
                    h = lambda X: sum(fn(X,M_,t)/B_**q for q,fn in f.items())*mp.exp(-(M_**2/(1-X)+t**2/X)/B_)
                    c = t**2/B_; pts = [0,c/50,c/5,c,10*c,100*c]+[mp.mpf(10)**(-j) for j in range(6,0,-1) if mp.mpf(10)**(-j) > 100*c]+[mp.mpf('.5'),1]
                    return (mp.quad(h,pts)*pf.p/pf.q + cq(M_,t,B_)/(12*t))*mp.exp(M_**2/B_)
                ts = [mp.mpf('.002')/2**j for j in range(7)]
                bas = lambda t: [1,t,t*mp.log(t),t**2,t**2*mp.log(t),t**3,t**3*mp.log(t)]
                res.append(mp.lu_solve(mp.matrix([bas(t) for t in ts]), mp.matrix([C(t) for t in ts]))[0])
        return res

    # ---- numerics --------------------------------------------------------------------------------------------------
    def numerics(self, MQ, s0, M2, qq, GG, m0sq, mq=0.0, MH=None):
        """returns dict: f_H, M_H (from the log-derivative), pole fraction, OPE hierarchy. MH: physical mass used in f_H."""
        t = sp.Symbol('t', positive=True); sub = lambda e: (self.pref.subs(ms,0)*e).subs(B,1/t)
        cond = {'qq': self.pref*(self.C_qq0+self.C_qq1)*qqS, 'GG': self.pref.subs(ms,0)*self.C_GG*GGS, 'mix': self.pref.subs(ms,0)*self.C_mix*m02*qqS}
        vals = {Ms:MQ, ms:mq, qqS:qq, GGS:GG, m02:m0sq}
        fc = {k: sp.lambdify(t, v.subs(B,1/t).subs(vals), 'mpmath') for k,v in cond.items()}
        r = sp.lambdify(s, self.rho.subs(vals) if mq else self.rho0.subs(vals), 'mpmath'); th = (MQ+mq)**2
        pert = lambda T, hi: mp.quad(lambda z: r(z)*mp.exp(-z*T), [th, hi] if hi != mp.inf else [th, s0, 2*s0, mp.inf])
        full = lambda T: pert(T, s0)+sum(f(T) for f in fc.values()); T = mp.mpf(1)/M2
        P = full(T); mH = mp.sqrt(-mp.diff(full, T)/P); mUse = MH or mH; n = HAD[self.c][1]
        cs = {k: f(T) for k, f in fc.items()}
        return {'f_H': mp.sqrt(P*mp.exp(mUse**2*T)/mUse**n), 'M_H': mH, 'pole_fraction': P/(pert(T, mp.inf)+sum(cs.values())),
                'share': {'pert': pert(T,s0)/P, **{k: v/P for k, v in cs.items()}}}

    # ---- output ----------------------------------------------------------------------------------------------------
    def steps(self):
        c = self.c; G = GAMMA[c]; vec = c in 'VA'; L = lambda e: sp.latex(e)
        nm = {sp.Symbol('kk'):sp.Symbol('k^2'), sp.Symbol('kp'):sp.Symbol(r'(k\cdot p)'), sp.Symbol('ke'):sp.Symbol(r'(k\cdot\epsilon)'), sp.Symbol('pp'):sp.Symbol('p^2'), sp.Symbol('M'):Ms, sp.Symbol('m'):ms}
        Gb = G.replace(r'\mu', r'\nu'); idx = r'_{\mu\nu}' if vec else ''
        strip = lambda e: sp.factor(sp.simplify(e*sp.exp(Ms**2/B)))
        ex = r'e^{-M_Q^2/M^2}'; LB = lambda e: L(strip(e)).replace('B^{2}','M^{4}').replace('B','M^{2}')
        gs = {'P':-1,'S':1,'V':-1,'A':1}[c]
        proj = r" With a polarisation vector $\epsilon\cdot p=0$, $\epsilon^2=-1$, the transverse part is $\Pi_T=\epsilon^\mu\epsilon^\nu\Pi_{\mu\nu}$, the coefficient of $-g_{\mu\nu}$." if vec else ''
        pf = {'P':r'(M_Q+m_q)^2\,','S':r'(M_Q-m_q)^2\,'}.get(c,''); pf0 = r'M_Q^2\,' if c in 'PS' else ''
        lhs = r'f_H^2M_H^%d\,e^{-M_H^2/M^2}' % HAD[c][1]; S = []
        a = lambda k,t,l,st='derived': S.append(Step(k,t,l,st))
        a('correlator','Correlation function', rf"\begin{{equation}}\Pi{idx}(p)=i\int d^4x\,e^{{ip\cdot x}}\,\langle0|T\{{j{'_\\mu' if vec else ''}(x)\,j^\dagger{'_\\nu' if vec else ''}(0)\}}|0\rangle,\qquad j{'_\\mu' if vec else ''}=\bar q\,{G}\,Q.\end{{equation}}"+proj, 'input')
        a('wick','Time-ordered product: Wick contraction', rf"\begin{{align}}\langle0|T\{{j(x)j^\dagger(0)\}}|0\rangle&=-\mathrm{{Tr}}\!\left[{G}\,S_Q^{{ij}}(x,0)\,{Gb}\,S_q^{{ji}}(0,x)\right]\nonumber\\&\quad+\langle\bar q^i_\alpha(x)\left[{G}\,S^{{ij}}_Q(x,0)\,{Gb}\right]_{{\alpha\beta}}q^j_\beta(0)\rangle,\\ S^{{(0)}}(k)&=\frac{{i(\slashed k+m)}}{{k^2-m^2}}.\end{{align}}The first term gives perturbation theory and $\GG$; in the second the light quarks go into the vacuum.")
        a('pert','Perturbative spectral density', rf"\begin{{align}}\Pi^{{\rm pert}}&=iN_c\int\!\frac{{d^4k}}{{(2\pi)^4}}\,\frac{{N(k,p)}}{{(k^2-M_Q^2)\,((k-p)^2-m_q^2)}},\\ N&={L(sp.sympify(self.trace.as_expr()).subs(nm))}.\end{{align}}Cutting both lines ($k^2=M_Q^2$, $2k\cdot p=s+M_Q^2-m_q^2$"+(r", $\langle(k\cdot\epsilon)^2\rangle=\lambda/12s$" if vec else "")+rf") gives, {f"with the factor ${pf}$ included and " if pf else "for "}$m_q\to0$,\begin{{equation}}\rho^{{\rm pert}}(s)=\frac1\pi\mathrm{{Im}}\,\Pi={L(self.rho0)}.\end{{equation}}")
        if c in 'PS':
            nlo = r"\rho^{(1)}&=\frac{3\alpha_sC_F}{16\pi^3}M_Q^2\,s\,(1-z)\Big\{\tfrac92(1-z)+2(1-z)\left[2\,\mathrm{Li}_2(z)+\ln z\ln(1-z)\right]\nonumber\\&\quad+(3-z)(1-2z)\ln z-(1-z)(5-2z)\ln(1-z)\nonumber\\&\quad+(1-3z)\left(3\ln\tfrac{\mu^2}{M_Q^2}+4\right)\Big\}."
        else:
            nlo = r"\rho^{(1)}&=\frac{3\alpha_sC_F}{16\pi^3}\,s\,\Big\{1-\tfrac52z+\tfrac23z^2+\tfrac56z^3\nonumber\\&\quad+\tfrac23(1-z)^2(2+z)\left[2\,\mathrm{Li}_2(z)+\ln z\ln(1-z)\right]-\tfrac z3(5+4z-5z^2)\ln z\nonumber\\&\quad-\tfrac13(1-z)^2(4+5z)\ln(1-z)-z(1-z^2)\left(3\ln\tfrac{\mu^2}{M_Q^2}+4\right)\Big\}."
        a('nlo',r'$O(\alpha_s)$ correction to the spectral density', rf"Gluon exchange, self-energies and real-gluon emission. In the $\overline{{\rm MS}}$ scheme with $M_Q=M_Q(\mu)$, $z=M_Q^2/s$, $C_F=4/3$ and $m_q=0$,\begin{{align}}{nlo}\end{{align}}For strange quarks the numerics use $\rho^{{(1)}}$ with the exact $m_s$ dependence, from a separate numerical calculation of the virtual and real diagrams.", 'literature; checked independently')
        nl = (r"1-\frac{\alpha_sC_F}{2\pi}\Big[\left(3\ln\tfrac{\mu^2}{M_Q^2}+4\right)\tfrac{M_Q^2}{M^2}-7-3\ln\tfrac{\mu^2}{M_Q^2}+3\,\Gamma\!\left(0,\tfrac{M_Q^2}{M^2}\right)e^{M_Q^2/M^2}\Big]" if c in 'PS' else
              r"1+\frac{\alpha_sC_F}{2\pi}\Big[1-\left(3\ln\tfrac{\mu^2}{M_Q^2}+4\right)\tfrac{M_Q^2}{M^2}+\tfrac{M_Q^2}{M^2}\,\Gamma\!\left(-1,\tfrac{M_Q^2}{M^2}\right)e^{M_Q^2/M^2}\Big]")
        a('qq','Quark condensate', rf"\begin{{equation}}\langle\bar q^i_\alpha(x)q^j_\beta(0)\rangle=\frac{{\delta^{{ij}}}}{{12}}\qq\left[1+\frac{{i m_q}}{{4}}\slashed x+\frac{{m_0^2}}{{16}}x^2+\dots\right]_{{\beta\alpha}},\qquad x^\mu\to-i\,\partial/\partial p_\mu,\end{{equation}}\begin{{equation}}\hat\Pi^{{\qq}}={pf}{ex}\left[{LB(self.C_qq0)}+{LB(self.C_qq1)}\right]\qq.\end{{equation}}At $O(\alpha_s)$ the $m_q$-independent term is multiplied by\begin{{equation}}{nl}.\end{{equation}}This factor was recomputed from the one-loop diagrams with a zero-momentum light quark.")
        a('mix','Mixed condensate', rf"Two sources: the $x^2$ term above, and one gluon emitted from the heavy line,\begin{{align}}S_Q^{{(1)}}(p)&=\frac{{g_s}}2G_{{\nu\mu}}\frac1{{\slashed p-M_Q}}\gamma^\mu\frac1{{\slashed p-M_Q}}\gamma^\nu\frac1{{\slashed p-M_Q}},\\ \langle\bar q^i_\alpha g_sG^A_{{\mu\nu}}q^j_\beta\rangle&=\frac{{\qGq}}{{192}}(\sigma_{{\mu\nu}})_{{\beta\alpha}}t^A_{{ji}}.\end{{align}}With $\qGq=m_0^2\qq$ and $m_q\to0$,\begin{{align}}\hat\Pi^{{(x^2)}}&={pf0}{ex}\left[{LB(self.C_mix_nonlocal)}\right]m_0^2\qq,\\ \hat\Pi^{{(\rm emission)}}&={pf0}{ex}\left[{LB(self.C_mix_gluon)}\right]m_0^2\qq,\\ \hat\Pi^{{\rm mix}}&={pf0}{ex}\left[{LB(self.C_mix)}\right]m_0^2\qq.\end{{align}}")
        a('GG','Gluon condensate', rf"Both gluons on $Q$, both on $q$, and one on each, using\begin{{align}}S^{{(n+1)}}(k)&=\frac{{g_s}}2G_{{\nu\mu}}\,S^{{(0)}}\gamma^\mu\frac{{\partial}}{{\partial k_\nu}}S^{{(n)}},\\ \langle G^A_{{\alpha\beta}}G^B_{{\mu\nu}}\rangle&=\frac{{\delta^{{AB}}}}{{96}}(g_{{\alpha\mu}}g_{{\beta\nu}}-g_{{\alpha\nu}}g_{{\beta\mu}})\langle G^2\rangle.\end{{align}}The sum diverges as $1/m_q$. That piece is the perturbative $\qq$ in the gluon background, $\qq_G=-\frac1{{12m_q}}\GG$, and must be removed to avoid double counting:\begin{{align}}C_{{GG}}&=\lim_{{m_q\to0}}\left[C^{{\rm diag}}_{{GG}}(m_q)+\frac{{C_{{\qq}}(m_q)}}{{12\,m_q}}\right],\\ \hat\Pi^{{GG}}&={pf0}{ex}\left({L(GG_CACHE[c])}\right)\GG.\end{{align}}The limit is taken numerically and rationalised ($12\,C_{{GG}}e^{{M_Q^2/M^2}}=\pm1$ to 13 digits at three values of $(M_Q^2,M^2)$).", 'derived; limit numerical')
        d6 = r"-\frac{16\pi}{27}\,\frac{\alpha_sr_{\rm vac}\qq^2}{M^2}\left(1-\frac{M_Q^2}{4M^2}-\frac{M_Q^4}{12M^4}\right)" if c in 'PS' else r"-\frac{32\pi}{81}\,\frac{\alpha_sr_{\rm vac}\qq^2}{M^2}\left(1+\frac{M_Q^2}{M^2}-\frac{M_Q^4}{8M^4}\right)"
        a('d6','Four-quark condensate', rf"Dimension 6, with the four-quark condensate written as $r_{{\rm vac}}\qq^2$ ($r_{{\rm vac}}=1$ is vacuum saturation):\begin{{equation}}\hat\Pi^{{(6)}}={pf0}{ex}\left[{d6}\right].\end{{equation}}", 'literature')
        a('hadron','Hadronic side, duality and Borel transform', rf"\begin{{equation}}\Pi^{{\rm had}}(p^2)=\frac{{f_H^2M_H^{HAD[c][1]}}}{{M_H^2-p^2}}+\int_{{s_h}}^\infty ds\,\frac{{\rho^h(s)}}{{s-p^2}},\qquad{HAD[c][0]},\end{{equation}}\begin{{equation}}\rho^h(s)\simeq\rho^{{\rm pert}}(s)\,\theta(s-s_0),\qquad\hat{{\mathcal B}}\,\frac1{{s-p^2}}=e^{{-s/M^2}}.\end{{equation}}", 'assumption: duality')
        a('sumrule','Sum rules', rf"\begin{{align}}{lhs}&=\int_{{(M_Q+m_q)^2}}^{{s_0}}\!\!ds\,e^{{-s/M^2}}\left[\rho^{{\rm pert}}+\rho^{{(1)}}\right]\nonumber\\&\quad+\hat\Pi^{{\qq}}+\hat\Pi^{{GG}}+\hat\Pi^{{\rm mix}}+\hat\Pi^{{(6)}}\equiv\hat\Pi(M^2,s_0),\\ M_H^2&=-\frac{{d}}{{d(1/M^2)}}\ln\hat\Pi(M^2,s_0).\end{{align}}The threshold $s_0$ is fixed by requiring $M_H$ to equal the measured mass. The first equation then predicts $f_H$. Not included: $O(\alpha_s^2)$ terms and $O(\alpha_s)$ corrections to the gluon and mixed condensates.")
        return S
    def show(self, key=None): show(self.steps(), key)
    def latex_string(self): return document(rf"Heavy-light two-point sum rule: $j=\bar q\,{GAMMA[self.c]}\,Q$", self.steps())
    def to_latex(self, path): open(path,'w').write(self.latex_string())
    def to_mathematica(self, path=None):
        mc = lambda e: sp.mathematica_code(e.subs({Ms:sp.Symbol('MQ'), s:sp.Symbol('s'), B:sp.Symbol('M2'), qqS:sp.Symbol('qq'), GGS:sp.Symbol('GG'), m02:sp.Symbol('m02')}))
        p0 = self.pref.subs(ms,0); cond = p0*(self.C_qq0*qqS+self.C_GG*GGS+self.C_mix*m02*qqS); n = HAD[self.c][1]
        t = f"""(* SumRuleLab: j = qbar Gamma Q, current {self.c}; LO, D<=5, m_q=0 *)
rho[s_, MQ_] := {mc(self.rho0)};
cond[M2_, MQ_, qq_, GG_, m02_] := {mc(cond)};
piHat[M2_?NumericQ, s0_?NumericQ, MQ_?NumericQ, qq_, GG_, m02_] := NIntegrate[rho[s, MQ] Exp[-s/M2], {{s, MQ^2, s0}}] + cond[M2, MQ, qq, GG, m02];
dPi[M2_?NumericQ, s0_?NumericQ, MQ_?NumericQ, qq_, GG_, m02_] := NIntegrate[-s rho[s, MQ] Exp[-s/M2], {{s, MQ^2, s0}}] + Module[{{t}}, D[cond[1/t, MQ, qq, GG, m02], t] /. t -> 1/M2];
massH[a__] := Sqrt[-dPi[a]/piHat[a]];
fH[mH_, M2_, a__] := Sqrt[piHat[M2, a] Exp[mH^2/M2]/mH^{n}];
"""
        if path: open(path,'w').write(t)
        return t

def heavy_heavy_steps(J, equal):
    """Steps for Qbar1 Gamma Q2 with two heavy quarks (equal or different masses). The <G^2> integrand comes from the engine."""
    T = TwoPoint(J); S = []; a = lambda k, ti, l, st='derived': S.append(Step(k, ti, l, st)); G = GAMMA[J]; vec = J in 'VA'; im = r'_\mu' if vec else ''
    M1, M2 = ('M_Q', 'M_Q') if equal else ('M_1', 'M_2')
    sg = '-' if J in 'PA' else '+'
    if J in 'PS':
        pf = {'P': '4M_Q^2' if equal else '(M_1+M_2)^2', 'S': '4M_Q^2' if equal else '(M_1-M_2)^2'}[J]
        lo = {('P', 1): r'\frac{3M_Q^2}{2\pi^2}\,s\,v', ('S', 1): r'\frac{3M_Q^2}{2\pi^2}\,s\,v^3'}.get((J, int(equal))) or rf'\frac{{3{pf}}}{{8\pi^2}}\,\frac{{\lambda^{{1/2}}}}{{s}}\left[s-(M_1{sg}M_2)^2\right]'
    else: lo = {('V', 1): r'\frac{s}{8\pi^2}\,v\,(3-v^2)', ('A', 1): r'\frac{s}{4\pi^2}\,v^3'}.get((J, int(equal))) or rf'\frac{{\lambda^{{1/2}}}}{{8\pi^2s}}\left[2s-M_1^2-M_2^2-\frac{{(M_1^2-M_2^2)^2}}{{s}}{"+" if J=="V" else "-"}6M_1M_2\right]'
    kin = r'$v=\sqrt{1-4M_Q^2/s}$' if equal else r'$\lambda=[s-(M_1+M_2)^2][s-(M_1-M_2)^2]$'
    pre = '' if vec else rf", with the factor ${pf}$ included"
    cur = rf"\bar Q\,{G}\,Q" if equal else rf"\bar Q_2\,{G}\,Q_1"
    a('correlator', 'Correlation function', rf"\begin{{equation}}\Pi(p)=i\int d^4x\,e^{{ip\cdot x}}\,\langle0|T\{{j{im}(x)\,j^\dagger{'_\\nu' if vec else ''}(0)\}}|0\rangle,\qquad j{im}={cur}.\end{{equation}}"+(r"The transverse part $\Pi_T$ is the coefficient of $-g_{\mu\nu}$." if vec else '')+(r" Annihilation diagrams are neglected." if equal else ''), 'input')
    a('wick', 'Time-ordered product: Wick contraction', rf"\begin{{equation}}\langle0|T\{{j(x)j^\dagger(0)\}}|0\rangle=-\mathrm{{Tr}}\!\left[{G}\,S_1^{{ij}}(x,0)\,{G.replace(chr(92)+'mu',chr(92)+'nu')}\,S_2^{{ji}}(0,x)\right].\end{{equation}}Heavy quarks do not condense, so only perturbation theory and gluon condensates appear.")
    a('pert', 'Perturbative spectral density', rf"With {kin}{pre},\begin{{equation}}\rho^{{\rm pert}}(s)={lo}.\end{{equation}}")
    n = {'V': r"\begin{align}\rho^{(1)}&=\frac{\alpha_sC_F}{\pi}\,\frac{s}{4\pi^2}\Big\{\tfrac{(1+v^2)(3-v^2)}2\left[2\mathrm{Li}_2(p)+\mathrm{Li}_2(p^2)+\ln p\,\ln\!\left((1-p)^2(1+p)\right)\right]\nonumber\\&\quad-v(3-v^2)\ln\!\left((1-p)^2(1+p)\right)-\tfrac{1-v}{16}(33-39v-17v^2+7v^3)\ln p\nonumber\\&\quad+\tfrac38v(5-3v^2)\Big\},\qquad p=\frac{1-v}{1+v}.\end{align}"}.get(J, '') if equal else ''
    a('nlo', r'$O(\alpha_s)$ correction to the spectral density', (r"Virtual and real-gluon diagrams, with exact quark masses. " + (n+r"This is the pole-mass form. " if n else r"No short closed form is quoted here. ")+r"The numerics use a table of $\rho^{(1)}/\rho^{\rm pert}$ from a direct numerical calculation, which reproduces the known equal-mass vector and pseudoscalar results and their moments. The pole masses are then converted to $\overline{\rm MS}$ masses:\begin{equation}M^{\rm pole}=M(\mu)\left[1+\frac{\alpha_sC_F}{4\pi}\left(4+3\ln\frac{\mu^2}{M^2}\right)\right].\end{equation}"), 'computed; checked')
    dg, pf_ = T.gg_diagrams(); tot = {}
    for d in dg.values():
        for q, e in d.items(): tot[q] = tot.get(q, 0)+e
    m1, m2 = sp.symbols('M_1 M_2', positive=True); mq = sp.Symbol('M_Q', positive=True)
    gg = lambda e: sp.latex(sp.factor(sp.together(pf_*e).subs({Ms: mq, ms: mq} if equal else {Ms: m1, ms: m2}))).replace('- 1\\right)', '-1\\right)')
    rows = r'\\'.join(rf"g_{q}&={gg(e)}" for q, e in sorted(tot.items()) if sp.simplify(e.subs({Ms: 1, ms: 1}) if equal else e) != 0)
    sx = r'\frac{M_Q^2}{x(1-x)}' if equal else r'\frac{M_1^2}{1-x}+\frac{M_2^2}{x}'
    a('GG', 'Gluon condensate', rf"Both gluons on either line, and one on each. With exact masses there is no infrared subtraction:\begin{{equation}}\hat\Pi^{{GG}}={'' if vec else pf+chr(92)+','}\GG\int_0^1\!dx\,e^{{-s_x/M^2}}\sum_n\frac{{g_n(x)}}{{M^{{2n}}}},\qquad s_x={sx},\end{{equation}}"+(rf"\begin{{align}}{rows}.\end{{align}}" if equal else r"The functions $g_n(x)$ come from the engine. They are long for unequal masses, so they are given in the Mathematica file and in nlo\_tables.json rather than here."))
    n_ = HAD[J][1]; nm = HAD[J][0] if not equal or vec else rf"2M_Q\langle0|\bar Q\,{G}\,Q|H\rangle=f_HM_H^2"
    if not equal: nm = nm.replace(r'\bar q', r'\bar Q_2').replace('M_Q', 'M_1').replace('m_q', 'M_2')
    if not equal or vec: nm = nm.replace('Q|', 'Q|' if equal else 'Q_1|').replace(r'\bar q', r'\bar Q')
    a('hadron', 'Hadronic side, duality and Borel transform', rf"\begin{{equation}}\Pi^{{\rm had}}=\frac{{f_H^2M_H^{n_}}}{{M_H^2-p^2}}+\int_{{s_h}}^\infty\!ds\,\frac{{\rho^h(s)}}{{s-p^2}},\qquad{nm},\end{{equation}}\begin{{equation}}\rho^h(s)\simeq\rho(s)\,\theta(s-s_0),\qquad\hat{{\mathcal B}}\,\frac1{{s-p^2}}=e^{{-s/M^2}}.\end{{equation}}", 'assumption: duality')
    a('sumrule', 'Sum rules', rf"\begin{{align}}f_H^2M_H^{n_}e^{{-M_H^2/M^2}}&=\int_{{({M1}+{M2})^2}}^{{s_0}}\!\!ds\,e^{{-s/M^2}}\left[\rho^{{\rm pert}}+\rho^{{(1)}}\right]+\hat\Pi^{{GG}}\equiv\hat\Pi(M^2,s_0),\\ M_H^2&=-\frac{{d}}{{d(1/M^2)}}\ln\hat\Pi(M^2,s_0).\end{{align}}The threshold $s_0$ is fixed by the measured mass. Not included: $O(\alpha_s^2)$ and Coulomb resummation, which matter most for bottomonium.")
    return S
