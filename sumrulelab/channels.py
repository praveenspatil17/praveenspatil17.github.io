"""Numerical two-point sum rules for heavy mesons at O(alpha_s): D, D_s, B, B_s (P, V, S, A), B_c, charmonium, bottomonium.
Pure Python (math only). MSbar masses; s0 fixed from the hadron mass; error budget by parameter variation. Units: GeV.

Perturbative part: exact in both masses at LO and O(alpha_s). The O(alpha_s) functions are closed forms for a massless light
quark and tables otherwise (computed by _sumrules/verify/genmass.py). Condensates through dimension 6 (heavy-light) and
<G^2> with exact masses (heavy-heavy)."""
import json, math, os
from math import pi, log, exp, sqrt
CF = 4/3
_T = json.load(open(os.path.join(os.path.dirname(__file__), 'nlo_tables.json')))
_GG = {J: {int(q): compile(e, 'gg', 'eval') for q, e in d.items()} for J, d in _T['gg'].items()}

def _leg(n):
    X, W = [], []
    for i in range(n):
        z = math.cos(pi*(i+.75)/(n+.5))
        for _ in range(100):
            p0, p1 = 1., z
            for k in range(2, n+1): p0, p1 = p1, ((2*k-1)*z*p1-(k-1)*p0)/k
            dp = n*(z*p1-p0)/(z*z-1); dz = p1/dp; z -= dz
            if abs(dz) < 1e-15: break
        X.append(z); W.append(2/((1-z*z)*dp*dp))
    return X, W
_X, _W = _leg(40)
def integrate(f, a, b):
    h, c = (b-a)/2, (a+b)/2; return h*sum(w*f(c+h*x) for x, w in zip(_X, _W))
def _bary(xs, ys, x):                                   # Chebyshev nodes of the first kind
    n = len(xs); a = b = 0.
    for k in range(n):
        if x == xs[k]: return ys[k]
        w = (-1)**k*math.sin(pi*(k+.5)/n)/(x-xs[k]); a += w*ys[k]; b += w
    return a/b
def li2(x):
    if x > 1: raise ValueError
    if x == 1: return pi**2/6
    if x > .5: return pi**2/6-log(x)*log(1-x)-li2(1-x)
    if x < -.5: return -li2(x/(x-1))-.5*log(1-x)**2
    s, t = 0., 1.
    for k in range(1, 80):
        t *= x; s += t/k/k
        if abs(t) < 1e-17: break
    return s
def e1(z):                                              # E1(z) = Gamma(0,z)
    if z < 1.5:
        s, t = -0.5772156649015329-log(z), 1.
        for k in range(1, 60): t *= -z/k; s -= t/k
        return s
    f = 0.
    for k in range(120, 0, -1): f = k/(1+k/(z+f))
    return exp(-z)/(z+f)

# ---------- running (4 loops) ------------------------------------------------------------------------------------------------
Z3, Z4, Z5 = 1.2020569031595942, pi**4/90, 1.0369277551433699
def _beta(n): return (11-2*n/3)/4, (102-38*n/3)/16, (2857/2-5033*n/18+325*n*n/54)/64, (149753/6+3564*Z3-(1078361/162+6508*Z3/27)*n+(50065/162+6472*Z3/81)*n*n+1093*n**3/729)/256
def _gam(n): return 1., (202/3-20*n/9)/16, (1249-(2216/27+160*Z3/3)*n-140*n*n/81)/64, (4603055/162+135680*Z3/27-8800*Z5+(-91723/27-34192*Z3/9+880*Z4+18400*Z5/9)*n+(5242/243+800*Z3/9-160*Z4/3)*n*n+(-332/243+64*Z3/27)*n**3)/256
def _run(a, lnm, L, n, N=60):                           # a=alpha_s/pi, L=ln(mu1^2/mu0^2)
    b, g = _beta(n), _gam(n); h = L/N
    F = lambda a: (-a*a*(b[0]+a*(b[1]+a*(b[2]+a*b[3]))), -a*(g[0]+a*(g[1]+a*(g[2]+a*g[3]))))
    for _ in range(N):
        k1 = F(a); k2 = F(a+h/2*k1[0]); k3 = F(a+h/2*k2[0]); k4 = F(a+h*k3[0])
        a += h/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); lnm += h/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
    return a, lnm
class Running:
    def __init__(self, aMZ, mb):
        self.mb = mb; self.a5, _ = _run(aMZ/pi, 0., 2*log(mb/91.188), 5)
        self.a4 = self.a5*(1+11/72*self.a5**2)
    def at(self, mu):                                   # nf = 4 below 2 m_b, 5 above
        L = 2*log(mu/self.mb); a, g = _run(self.a4, 0., L, 4) if mu < 2*self.mb else _run(self.a5, 0., L, 5); return a*pi, g
    def mass(self, m, mu0, mu): return m*exp(self.at(mu)[1]-self.at(mu0)[1])

# ---------- leading order, exact in both masses ----------------------------------------------------------------------------------
def rho0(J, s, M, m):
    """M>0; P and S include the factor (M+m)^2 and (M-m)^2 (4M^2 for equal-mass scalar)."""
    if J in 'PA': m = -m
    lam = (s-(M+m)**2)*(s-(M-m)**2)
    if lam <= 0: return 0.
    r = sqrt(lam)/s
    if J in 'PS': return 3/(8*pi*pi)*(4*M*M if m == M else (M-m)**2)*(s-(M+m)**2)*r
    return r/(8*pi*pi)*(2*s-M*M-m*m-(M*M-m*m)**2/s+6*M*m)
def fmassless(J, x):
    c = 2*li2(x)+log(x)*log(1-x)+1.5*log(x/(1-x))-log(1-x)+x*log((1-x)/x)-x/(1-x)*log(x)
    if J in 'PS': return 2.25+c
    return 3.25+c+((3+x)*(1-x)*log((1-x)/x)-2*x/(1-x)**2*log(x)-5-2*x-2*x/(1-x))/(2+x)
def fnlo(J, s, M, m):
    """rho_1/rho_0 in units CF alpha_s/pi, pole masses."""
    if m == 0: return fmassless(J, M*M/s)
    r = m/M
    v = sqrt(max(1-(M+m)**2/s, 1e-12))
    if r < .16: return _bary(_T['slr'], [_bary(_T['sv'], row, v) for row in _T['st'][J]], log(max(r, .006)))/v
    if m == M: return _bary(_T['v'], _T['eq'][J], v)/v
    return _bary(_T['r'], [_bary(_T['v'], row, v) for row in _T['bc'][J]], r)/v

QUARK = {'u': 0, 's': 1, 'c': 2, 'b': 3}
DEF = dict(aMZ=.1180, mb=4.186, mc=1.2729, ms=.0929, cbrt=.275, kappa=.8, GG=.012, m02=.8, rvac=.55, order=1)
ERR = dict(aMZ=(.0009, .0009), mb=(.006, .006), mc=(.0045, .0045), ms=(.0007, .0007), cbrt=(.010, .010), kappa=(.3, .3), GG=(.012, .006), m02=(.2, .2), rvac=(.45, .45))

class Channel:
    def __init__(self, Q, q, J, **par):
        self.Q, self.q, self.J = Q, q, J; self.p = {**DEF, **par}; p = self.p; self.hh = q in 'cb'
        self.run = Running(p['aMZ'], p['mb'])
    def setup(self, mu):
        p, R = self.p, self.run; as_ = R.at(mu)[0]; M = R.mass(p['m'+self.Q], p['m'+self.Q], mu)
        m = M if self.q == self.Q else 0. if self.q == 'u' else R.mass(p['ms'], 2., mu) if self.q == 's' else R.mass(p['mc'], p['mc'], mu)
        qq = -p['cbrt']**3*R.mass(1., mu, 2.)*(p['kappa'] if self.q == 's' else 1)
        return as_, M, m, qq
    def terms(self, T, s0, mu, st=None):
        """Borel-transformed terms at T=1/M^2."""
        as_, M, m, qq = st or self.setup(mu); J, p = self.J, self.p; o = p['order']; a = as_*o; t = {}
        th = (M+m)**2; vm = sqrt(max(0., 1-th/s0))
        def I0(M, m):
            th = (M+m)**2; vm = sqrt(max(0., 1-th/s0))
            return integrate(lambda v: (lambda s: rho0(J, s, M, m)*exp(-s*T)*2*v*s*s/th)(th/(1-v*v)), 0, vm)
        t['pert'] = I0(M, m)
        if o:
            h = 1e-4; L = lambda q: a*CF/(4*pi)*(4+3*log(mu*mu/q/q))
            n1 = a*CF/pi*integrate(lambda v: (lambda s: rho0(J, s, M, m)*fnlo(J, s, M, m)*exp(-s*T)*2*v*s*s/th)(th/(1-v*v)), 0, vm)
            if m == M: n1 += L(M)*(I0(M*(1+h), M*(1+h))-I0(M*(1-h), M*(1-h)))/(2*h)
            else:
                n1 += L(M)*(I0(M*(1+h), m)-I0(M*(1-h), m))/(2*h)
                if m > 0: n1 += L(m)*(I0(M, m*(1+h))-I0(M, m*(1-h)))/(2*h)
            t['nlo'] = n1
        if self.hh:
            pf = {'P': (M+m)**2, 'S': 4*M*M if m == M else (M-m)**2}.get(J, 1.)
            def f(x):
                g = {'x': x, 'M': M, 'm': m}; return sum(eval(c, {}, g)*T**q for q, c in _GG[J].items())*exp(-(M*M/(1-x)+m*m/x)*T)
            t['GG'] = pf*p['GG']*(integrate(f, 0, .5)+integrate(f, .5, 1))
            return t
        z = M*M*T; E = exp(-z); ch = 1 if J in 'PV' else -1; L = log(mu*mu/M/M); PS = J in 'PS'; pf = (M+ch*m)**2*E if PS else E
        k = a*CF/(2*pi)
        nl = 1-k*((3*L+4)*z-7-3*L+3*e1(z)*exp(z)) if PS else 1+k*(1-(3*L+4)*z+1-z*exp(z)*e1(z))      # z e^z Gamma(-1,z) = 1 - z e^z E1(z)
        t['qq'] = pf*qq*(-ch*M*nl+m/2*(1+z if PS else z))
        t['GG'] = pf*p['GG']/12*(1 if PS else -1)
        t['mix'] = pf*p['m02']*qq*(-ch*M*T/2*(1-z/2) if PS else ch*M*z*T/4)
        t['d6'] = -pf*pi*p['rvac']*as_*qq*qq*T*(16/27*(1-z/4-z*z/12) if PS else 32/81*(1+z-z*z/8))
        return t
    def point(self, s0, M2, mu, MH=None, st=None):
        T = 1/M2; st = st or self.setup(mu); t = self.terms(T, s0, mu, st); P = sum(t.values()); h = 1e-4*T
        dP = (sum(self.terms(T-h, s0, mu, st).values())-sum(self.terms(T+h, s0, mu, st).values()))/(2*h)
        if P <= 0 or dP <= 0: return None
        mh = sqrt(dP/P); mm = MH or mh; n = 4 if self.J in 'PS' else 2
        return dict(f=sqrt(P*exp(mm*mm*T)/mm**n), M=mh, terms={k: v/P for k, v in t.items()}, P=P)
    def pole(self, s0, M2, mu):
        a = sum(self.terms(1/M2, s0, mu).values()); b = sum(self.terms(1/M2, s0+40*M2, mu).values()); return a/b
    def fit_s0(self, MH, M2, mu):
        """s0 from M_H(s0) = MH; None if there is no solution."""
        st = self.setup(mu); g = lambda s0: (lambda r: r['M']-MH if r else None)(self.point(s0, M2, mu, None, st))
        lo, hi = max(MH, st[1]+st[2])+.05, MH+2.5; prev = None
        for i in range(26):
            e = lo+(hi-lo)*i/25; y = g(e*e)
            if y is not None and prev and prev[1] < 0 <= y:
                a, b = prev[0], e
                for _ in range(34):
                    c = (a+b)/2; w = g(c*c)
                    if w is None or w < 0: a = c
                    else: b = c
                return ((a+b)/2)**2
            if y is not None: prev = (e, y)
        return None
    def result(self, MH, M2, mu):
        s0 = self.fit_s0(MH, M2, mu)
        return None if s0 is None else {**self.point(s0, M2, mu, MH), 's0': s0, 'pole': self.pole(s0, M2, mu)}
    def budget(self, MH, M2, mu, dM2, mur):
        """central value and quadrature errors; s0 refitted for every variation."""
        c = self.result(MH, M2, mu); f0 = c['f']; out = {}
        def d(**k):
            try:
                ch = Channel(self.Q, self.q, self.J, **{**self.p, **k.get('p', {})}); r = ch.result(MH, k.get('M2', M2), k.get('mu', mu)); return r['f']-f0 if r else float('nan')
            except (ValueError, OverflowError): return float('nan')
        out['mu'] = [d(mu=x) for x in mur]; out['M2'] = [d(M2=x) for x in dM2]
        use = ['aMZ', 'm'+self.Q]+([] if self.hh else ['cbrt', 'm02', 'rvac'])+['GG']+(['ms', 'kappa'] if self.q == 's' else [])+(['mc'] if (self.q, self.Q) == ('c', 'b') else [])
        for k in use: out[k] = [d(p={k: self.p[k]+ERR[k][0]}), d(p={k: self.p[k]-ERR[k][1]})]
        up = sqrt(sum(max(0, *[z for z in v if z == z] or [0])**2 for v in out.values())); dn = sqrt(sum(min(0, *[z for z in v if z == z] or [0])**2 for v in out.values()))
        return c, up, dn, out
