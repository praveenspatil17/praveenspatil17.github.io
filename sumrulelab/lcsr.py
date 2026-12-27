"""Light-cone sum rules with pion and kaon distribution amplitudes: f_+, f_0, f_T for B->pi, B->K, B_s->K, D->pi, D->K.
Leading order in alpha_s, two-particle twist 2 and twist 3 (asymptotic twist-3 amplitudes). Units: GeV."""
import mpmath as mp
from math import exp, sqrt
from .steps import Step, show, document
from .channels import Channel, Running, integrate, DEF

# meson masses: PDG 2026 (charge states as named); a_n at 1 GeV, thresholds and Borel parameters: see `src`
PROC = {
 'B->pi': dict(Q='b', H='B', q='u', mH=5.2797, mP=.1396, P='pi', sgn=0, s0=35.75, M2=16., mu=3., mV=5.3247),
 'B->K':  dict(Q='b', H='B', q='u', mH=5.2797, mP=.4937, P='K', sgn=1, s0=35.75, M2=16., mu=3., mV=5.4154),
 'Bs->K': dict(Q='b', H='Bs', q='s', mH=5.3669, mP=.4937, P='K', sgn=-1, s0=36.75, M2=16., mu=3., mV=5.3247),
 'D->pi': dict(Q='c', H='D', q='u', mH=1.8697, mP=.1396, P='pi', sgn=0, s0=7., M2=4.5, mu=1.5, mV=2.0103),
 'D->K':  dict(Q='c', H='D', q='u', mH=1.8697, mP=.4937, P='K', sgn=1, s0=7., M2=4.5, mu=1.5, mV=2.1122)}
LCDA = {'pi': dict(f=.1302, a1=0., a2=.16, a4=.04), 'K': dict(f=.1557, a1=.07, a2=.24, a4=0.)}
FLAG_F = {'B': .1900, 'Bs': .2303, 'D': .2120}

class LCSR:
    def __init__(self, proc='B->pi', fH=None, mud=.00345, **over):
        self.proc = proc; self.c = {**PROC[proc], **{k: v for k, v in over.items() if k in PROC[proc]}}
        self.l = {**LCDA[self.c['P']], **{k: v for k, v in over.items() if k in ('f', 'a1', 'a2', 'a4')}}
        p = {**DEF, **{k: v for k, v in over.items() if k in DEF}}; R = Running(p['aMZ'], p['mb']); mu = self.c['mu']
        self.mQ = over.get('mQ') or R.mass(p['m'+self.c['Q']], p['m'+self.c['Q']], mu)
        r = R.at(mu)[0]/R.at(1.)[0] if mu != 1 else 1.; b0 = 11-2*4/3
        g = lambda n: 4/3*(4*sum(1/k for k in range(1, n+2))-3-2/((n+1)*(n+2)))
        self.a = {n: self.l[f'a{n}']*r**(g(n)/b0) for n in (1, 2, 4)}; self.a[1] *= self.c['sgn']
        light = mud*2 if self.c['P'] == 'pi' else p['ms']+mud
        self.muP = self.c['mP']**2/R.mass(light, 2., mu)
        if fH is None: fH = FLAG_F[self.c['H']]
        elif fH == 'LO': c = Channel(self.c['Q'], self.c['q'], 'P', order=0, **{k: v for k, v in over.items() if k in DEF}); fH = c.result(self.c['mH'], 5.5 if self.c['Q'] == 'b' else 2., mu)['f']
        self.fH = fH
    def phi(self, u):
        x = 2*u-1; a = self.a
        return 6*u*(1-u)*(1+a[1]*3*x+a[2]*1.5*(5*x*x-1)+a[4]*1.875*(21*x**4-14*x*x+1))
    def ff(self, q2, twist=3):
        """dict of f_+, f_0, f_T. Valid for q2 well below m_Q^2 (B: up to about 12 GeV^2, D: about 0)."""
        c = self.c; m, mH, mP, M2, s0 = self.mQ, c['mH'], c['mP'], c['M2'], c['s0']; k = mP*mP
        if q2 >= m*m: raise ValueError('q2 must stay below m_Q^2')
        su = lambda u: (m*m-q2*(1-u))/u+(1-u)*k                       # (p+q)^2 at the pole of the quark propagator
        b = s0-q2-k; u0 = (-b+sqrt(b*b+4*k*(m*m-q2)))/(2*k) if k > 0 else (m*m-q2)/(s0-q2)
        N = m*m*self.l['f']/(2*mH*mH*self.fH); I = lambda f: integrate(lambda u: exp((mH*mH-su(u))/M2)*f(u), u0, 1)
        r = self.muP/m if twist >= 3 else 0.; ps = lambda u: 6*u*(1-u); d = lambda u: 6*(1-2*u)
        fp = N*I(lambda u: self.phi(u)/u+r*(1+(2*ps(u)/u-(m*m+q2)/(m*m-q2)*d(u))/6))
        fs = 2*N*I(lambda u: r*(1/u+d(u)/(6*u)))                      # f_+ + f_-
        fT = N*(mH+mP)/m*I(lambda u: self.phi(u)/u-r*m*m/(3*(m*m-q2))*d(u))
        return {'fp': fp, 'f0': fp+q2/(mH*mH-mP*mP)*(fs-fp), 'fT': fT}
    def steps(self): return _steps()
    def show(self, key=None): show(self.steps(), key)
    def latex_string(self): return document(r"Light-cone sum rules for heavy-to-light form factors", self.steps())
    def to_latex(self, path): open(path, 'w').write(self.latex_string())

def _steps():
    return [
     Step('correlator', 'Correlation function', r"For a heavy meson $H=(Q\bar q_2)$ and a light pseudoscalar $P=(q_1\bar q_2)$ with $p^2\simeq0$,\begin{equation}\Pi_\mu(p,q)=i\int d^4x\,e^{iq\cdot x}\langle P(p)|T\{\bar q_1(x)\Gamma_\mu Q(x),\,m_Q\bar Q(0)i\gamma_5q_2(0)\}|0\rangle,\end{equation}with $\Gamma_\mu=\gamma_\mu$ for $f_+,f_0$ and $\Gamma_\mu=-i\sigma_{\mu\nu}q^\nu$ for $f_T$.", 'input'),
     Step('wick', 'Time-ordered product: heavy-quark contraction', r"\begin{align}\Pi_\mu&=i\,m_Q\int d^4x\,e^{iq\cdot x}\,\langle P(p)|\bar q_1(x)\,\Gamma_\mu\,S_Q(x,0)\,i\gamma_5\,q_2(0)|0\rangle,\\ S_Q(k)&=\frac{i(\slashed k+m_Q)}{k^2-m_Q^2}.\end{align}", 'by hand'),
     Step('lcda', 'Light-cone expansion of the meson matrix element', r"\begin{align}\langle P(p)|\bar q^i_{1\alpha}(x)q^j_{2\beta}(0)|0\rangle&=\frac{i\delta^{ij}f_P}{12}\int_0^1du\,e^{iup\cdot x}\Big\{\slashed p\gamma_5\,\varphi(u)-\mu_P\gamma_5\,\phi^p(u)\nonumber\\&\quad+\frac{\mu_P}6\gamma_5\sigma_{\rho\tau}p^\rho x^\tau\phi^\sigma(u)\Big\}_{\beta\alpha}+\dots,\\ \mu_P&=\frac{m_P^2}{m_{q_1}+m_{q_2}}.\end{align}Twist 2: $\varphi(u)=6u(1-u)\left[1+\sum_na_nC_n^{3/2}(2u-1)\right]$. Twist 3, asymptotic: $\phi^p=1$, $\phi^\sigma=6u(1-u)$.", 'standard projector'),
     Step('ope', 'Operator product expansion', r"With $\Delta=m_Q^2-(1-u)q^2-u(p+q)^2$ and $\Pi_\mu=F\,p_\mu+\tilde F\,q_\mu$,\begin{align}F&=m_Q^2f_P\int_0^1\!\frac{du}{\Delta}\left\{\varphi+\frac{\mu_P}{m_Q}\left[u\phi^p+\frac16\left(2+\frac{m_Q^2+q^2}{\Delta}\right)\phi^\sigma\right]\right\},\\ \tilde F&=m_Qf_P\mu_P\int_0^1\!\frac{du}{\Delta}\left\{\phi^p+\frac{\phi^\sigma}{6u}\left[1-\frac{m_Q^2-q^2}{\Delta}\right]\right\}.\end{align}The tensor current gives $F^T=m_Qf_P\int_0^1\frac{du}\Delta\left\{\varphi+\frac{m_Q\mu_P}{3\Delta}\phi^\sigma\right\}$.", 'standard result; checked'),
     Step('hadron', 'Hadronic side, duality and Borel transform', r"\begin{equation}F=\frac{2f_Hm_H^2f_+(q^2)}{m_H^2-(p+q)^2}+\dots,\qquad\tilde F=\frac{f_Hm_H^2\,[f_+(q^2)+f_-(q^2)]}{m_H^2-(p+q)^2}+\dots\end{equation}The higher states are replaced by the OPE spectral density above $s_0$. This limits the integration to $u>u_0$, where $u_0$ solves $s(u_0)=s_0$ with\begin{equation}s(u)=\frac{m_Q^2-(1-u)q^2}{u}+(1-u)m_P^2.\end{equation}", 'assumption: duality'),
     Step('sumrule', 'Sum rules', r"\begin{align}f_+&=\frac{m_Q^2f_P}{2m_H^2f_H}\int_{u_0}^1\!du\,e^{\frac{m_H^2-s(u)}{M^2}}\bigg\{\frac{\varphi}u\nonumber\\&\quad+\frac{\mu_P}{m_Q}\left[\phi^p+\frac{\phi^\sigma}{3u}-\frac{m_Q^2+q^2}{6(m_Q^2-q^2)}\frac{d\phi^\sigma}{du}\right]\bigg\},\\ f_++f_-&=\frac{m_Qf_P\mu_P}{m_H^2f_H}\int_{u_0}^1\!du\,e^{\frac{m_H^2-s(u)}{M^2}}\left\{\frac{\phi^p}u+\frac1{6u}\frac{d\phi^\sigma}{du}\right\},\\ f_T&=\frac{(m_H+m_P)m_Qf_P}{2m_H^2f_H}\int_{u_0}^1\!du\,e^{\frac{m_H^2-s(u)}{M^2}}\left\{\frac\varphi u-\frac{m_Q\mu_P}{3(m_Q^2-q^2)}\frac{d\phi^\sigma}{du}\right\},\\ f_0&=f_++\frac{q^2}{m_H^2-m_P^2}\,f_-.\end{align}Not included: $O(\alpha_s)$ corrections, three-particle and twist-4 terms, and $m_P^2$ corrections beyond the exponent.", 'by hand; checked against EOS')]

class PionLCSR:
    """v0.1 interface: twist-2 f_+ with explicit inputs."""
    def __init__(self, a2=0.16, a4=0.04): self.a2, self.a4 = a2, a4
    def phi(self, u): return 6*u*(1-u)*(1+self.a2*mp.gegenbauer(2,1.5,2*u-1)+self.a4*mp.gegenbauer(4,1.5,2*u-1))
    def fplus(self, q2, mb, mB, fB, fpi, s0, M2):
        u0 = (mb**2-q2)/(s0-q2)
        return fpi*mb**2/(2*fB*mB**2)*mp.exp(mB**2/M2)*mp.quad(lambda u: self.phi(u)/u*mp.exp(-(mb**2-(1-u)*q2)/(u*M2)), [u0,1])
