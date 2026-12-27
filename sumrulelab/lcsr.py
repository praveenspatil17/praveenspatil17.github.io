"""B -> pi f_+ from an LCSR with pion LCDAs: LO, TWIST 2 ONLY (a proof of principle, not a prediction)."""
import mpmath as mp
from .steps import Step, show, document
class PionLCSR:
    def __init__(self, a2=0.16, a4=0.04): self.a2, self.a4 = a2, a4
    def phi(self, u): return 6*u*(1-u)*(1+self.a2*mp.gegenbauer(2,1.5,2*u-1)+self.a4*mp.gegenbauer(4,1.5,2*u-1))
    def fplus(self, q2, mb, mB, fB, fpi, s0, M2):
        u0 = (mb**2-q2)/(s0-q2)
        return fpi*mb**2/(2*fB*mB**2)*mp.exp(mB**2/M2)*mp.quad(lambda u: self.phi(u)/u*mp.exp(-(mb**2-(1-u)*q2)/(u*M2)), [u0,1])
    def steps(self):
        S = [Step('correlator','Correlation function',r"\begin{equation}\Pi_\mu(p,q)=i\int d^4x\,e^{iq\cdot x}\langle\pi(p)|T\{\bar u(x)\gamma_\mu b(x),\,m_b\bar b(0)i\gamma_5d(0)\}|0\rangle.\end{equation}",'input'),
         Step('wick','Contraction and light-cone OPE',r"\begin{equation}\langle\pi(p)|\bar u^i_\alpha(x)d^j_\beta(0)|0\rangle=\frac{\delta^{ij}}3\,\frac{if_\pi}4(\slashed p\gamma_5)_{\beta\alpha}\int_0^1du\,e^{iup\cdot x}\varphi_\pi(u)+\text{(twist $\ge3$)}\end{equation}\begin{align}\Pi_\mu&=-m_b\int_0^1du\,\varphi_\pi(u)\,\mathrm{Tr}\!\left[\gamma_\mu(\slashed q+u\slashed p+m_b)i\gamma_5\,\tfrac{if_\pi}4\slashed p\gamma_5\right]\frac1{(q+up)^2-m_b^2}\\&=f_\pi m_b^2\,p_\mu\int_0^1\frac{du\,\varphi_\pi(u)}{m_b^2-(1-u)q^2-u(p+q)^2}.\end{align}",'by hand; trace checked'),
         Step('sumrule','Sum rule',r"\begin{align}f_+(q^2)\big|_{\rm tw\,2}&=\frac{f_\pi m_b^2}{2f_Bm_B^2}\,e^{m_B^2/M^2}\int_{u_0}^1\frac{du}u\,\varphi_\pi(u)\exp\!\left[-\frac{m_b^2-(1-u)q^2}{uM^2}\right],\\u_0&=\frac{m_b^2-q^2}{s_0-q^2}.\end{align}Not included: twist 3 (chirally enhanced, comparable in size to twist 2), twist 4 and $O(\alpha_s)$.",'by hand; duality assumed')]
        return S
    def show(self, key=None): show(self.steps(), key)
    def latex_string(self): return document(r"$B\to\pi$ light-cone sum rule at leading twist", self.steps())
    def to_latex(self, path): open(path,'w').write(self.latex_string())
