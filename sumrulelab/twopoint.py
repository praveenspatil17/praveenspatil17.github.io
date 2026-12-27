"""Heavy-light two-point SVZ sum rules, currents j = qbar Gamma Q with Gamma = i g5 (P), 1 (S), g_mu (V), g_mu g5 (A).
LO in alpha_s, OPE through dimension 5. Conventions: D = d - i g A, <qbar g sigma.G q> = m0^2 <qbar q>, m0^2 > 0."""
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
        a('qq','Quark condensate', rf"\begin{{equation}}\langle\bar q^i_\alpha(x)q^j_\beta(0)\rangle=\frac{{\delta^{{ij}}}}{{12}}\qq\left[1+\frac{{i m_q}}{{4}}\slashed x+\frac{{m_0^2}}{{16}}x^2+\dots\right]_{{\beta\alpha}},\qquad x^\mu\to-i\,\partial/\partial p_\mu,\end{{equation}}\begin{{equation}}\hat\Pi^{{\qq}}={pf}{ex}\left[{LB(self.C_qq0)}+{LB(self.C_qq1)}\right]\qq.\end{{equation}}")
        a('mix','Mixed condensate', rf"Two sources: the $x^2$ term above, and one gluon emitted from the heavy line,\begin{{align}}S_Q^{{(1)}}(p)&=\frac{{g_s}}2G_{{\nu\mu}}\frac1{{\slashed p-M_Q}}\gamma^\mu\frac1{{\slashed p-M_Q}}\gamma^\nu\frac1{{\slashed p-M_Q}},\\ \langle\bar q^i_\alpha g_sG^A_{{\mu\nu}}q^j_\beta\rangle&=\frac{{\qGq}}{{192}}(\sigma_{{\mu\nu}})_{{\beta\alpha}}t^A_{{ji}}.\end{{align}}With $\qGq=m_0^2\qq$ and $m_q\to0$,\begin{{align}}\hat\Pi^{{(x^2)}}&={pf0}{ex}\left[{LB(self.C_mix_nonlocal)}\right]m_0^2\qq,\\ \hat\Pi^{{(\rm emission)}}&={pf0}{ex}\left[{LB(self.C_mix_gluon)}\right]m_0^2\qq,\\ \hat\Pi^{{\rm mix}}&={pf0}{ex}\left[{LB(self.C_mix)}\right]m_0^2\qq.\end{{align}}")
        a('GG','Gluon condensate', rf"Both gluons on $Q$, both on $q$, and one on each, using\begin{{align}}S^{{(n+1)}}(k)&=\frac{{g_s}}2G_{{\nu\mu}}\,S^{{(0)}}\gamma^\mu\frac{{\partial}}{{\partial k_\nu}}S^{{(n)}},\\ \langle G^A_{{\alpha\beta}}G^B_{{\mu\nu}}\rangle&=\frac{{\delta^{{AB}}}}{{96}}(g_{{\alpha\mu}}g_{{\beta\nu}}-g_{{\alpha\nu}}g_{{\beta\mu}})\langle G^2\rangle.\end{{align}}The sum diverges as $1/m_q$. That piece is the perturbative $\qq$ in the gluon background, $\qq_G=-\frac1{{12m_q}}\GG$, and must be removed to avoid double counting:\begin{{align}}C_{{GG}}&=\lim_{{m_q\to0}}\left[C^{{\rm diag}}_{{GG}}(m_q)+\frac{{C_{{\qq}}(m_q)}}{{12\,m_q}}\right],\\ \hat\Pi^{{GG}}&={pf0}{ex}\left({L(GG_CACHE[c])}\right)\GG.\end{{align}}The limit is taken numerically and rationalised ($12\,C_{{GG}}e^{{M_Q^2/M^2}}=\pm1$ to 13 digits at three values of $(M_Q^2,M^2)$).", 'derived; limit numerical')
        a('hadron','Hadronic side, duality and Borel transform', rf"\begin{{equation}}\Pi^{{\rm had}}(p^2)=\frac{{f_H^2M_H^{HAD[c][1]}}}{{M_H^2-p^2}}+\int_{{s_h}}^\infty ds\,\frac{{\rho^h(s)}}{{s-p^2}},\qquad{HAD[c][0]},\end{{equation}}\begin{{equation}}\rho^h(s)\simeq\rho^{{\rm pert}}(s)\,\theta(s-s_0),\qquad\hat{{\mathcal B}}\,\frac1{{s-p^2}}=e^{{-s/M^2}}.\end{{equation}}", 'assumption: duality')
        a('sumrule','Sum rules', rf"\begin{{align}}{lhs}&=\int_{{M_Q^2}}^{{s_0}}\!ds\,e^{{-s/M^2}}\,\rho^{{\rm pert}}(s)+\hat\Pi^{{\qq}}+\hat\Pi^{{GG}}+\hat\Pi^{{\rm mix}}\equiv\hat\Pi(M^2,s_0),\\ M_H^2&=-\frac{{d}}{{d(1/M^2)}}\ln\hat\Pi(M^2,s_0).\end{{align}}Not included: $O(\alpha_s)$ corrections and dimension-6 terms.")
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
