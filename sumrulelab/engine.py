"""Dirac traces, background-field propagators, one-loop reduction and Borel transforms (exact arithmetic)."""
from functools import lru_cache
from fractions import Fraction
from math import factorial
import sympy as sp
from sympy.polys.rings import ring
from sympy import QQ_I, QQ, I

# scalar products: kk=k^2, kp=k.p, ke=k.e, pp=p^2 ; e.p=0, e^2=-1 ; masses M (heavy), m (light)
R, kk, kp, ke, pp, M, m, nk, np1 = ring("kk,kp,ke,pp,M,m,nk,np1", QQ_I)   # nk=n.k, np1=n.p: auxiliary vector n
i_ = R(QQ_I(0, 1))
DOT = {('k','k'):kk, ('k','p'):kp, ('e','k'):ke, ('p','p'):pp, ('e','p'):R(0), ('e','e'):R(-1), ('k','n_'):nk, ('n_','p'):np1}
VEC = {'k','p','e','n_'}
dot = lambda a,b: DOT[tuple(sorted((a,b)))]

@lru_cache(maxsize=None)
def tr(ch):
    """Tr of a chain of slashed vectors ('k','p','e') and contracted indices (any other label, appearing twice)."""
    n = len(ch)
    if n == 0: return R(4)
    if n % 2: return R(0)
    best = None
    for a in range(n):
        for b in range(a+1, n):
            if ch[a] == ch[b]:
                d = min(b-a, n-(b-a))
                if best is None or d < best[0]: best = (d, a, b)
    if best is None:                               # all distinct vectors: standard expansion
        return sum(((-1)**(j-1)*dot(ch[0],ch[j])*tr(ch[1:j]+ch[j+1:]) for j in range(1,n)), R(0))
    d, a, b = best
    ch = ch[a:]+ch[:a] if b-a == d else ch[b:]+ch[:b]   # cyclic: pair now sits at 0 and d
    s = ch[0]
    if d == 1: return (dot(s,s) if s in VEC else R(4))*tr(ch[2:])
    y = ch[d-1]                                    # ... y s ... = 2 y.s - s y
    rest = ch[:d-1]+ch[d+1:]
    out = -tr(ch[:d-1]+(s,y)+ch[d+1:])
    if s in VEC and y in VEC: out += 2*dot(s,y)*tr(rest)
    else:
        old, new = (s, y) if s not in VEC else (y, s)
        out += 2*tr(tuple(new if c == old else c for c in rest))
    return out

class Chain(dict):
    """Linear combination {tuple of gammas: ring coefficient}; the label '5' is gamma5."""
    def __mul__(s, o):
        if not isinstance(o, Chain): return Chain({k:v*o for k,v in s.items()})
        r = Chain()
        for a,x in s.items():
            for b,y in o.items(): r[a+b] = r.get(a+b, R(0)) + x*y
        return r
    def __add__(s, o):
        r = Chain(s)
        for k,v in o.items(): r[k] = r.get(k, R(0)) + v
        return r
    def trace(s):
        t = R(0)
        for ch, c in s.items():
            pos = [j for j,x in enumerate(ch) if x == '5']
            if len(pos) == 2: ch, c = tuple(x for x in ch if x != '5'), c*(-1)**(pos[1]-pos[0]-1)
            elif pos: raise ValueError("odd number of gamma5: epsilon tensors are not implemented")
            t += c*tr(ch)
        return t

one = Chain({():R(1)}); g = lambda *a: Chain({a:R(1)})
sig = lambda a,b: Chain({(a,b):i_/2, (b,a):-i_/2})
def slash(mass, vecs): # numerator (vslash + mass), v given as list of (label, coefficient)
    c = Chain({():R(mass)})
    for v,x in vecs: c = c + Chain({(v,):R(x)})
    return c

# interpolating currents j = qbar Gamma Q: (Gamma, Gammabar)
CUR = {'P':(g('5')*i_, g('5')*i_), 'S':(one, one), 'V':(g('e'), g('e')), 'A':(g('e','5'), g('e','5'))}

def heavy1(N):           # S1 = (g/2) G_{nu mu} X^-1 g^mu X^-1 g^nu X^-1 : chain, #denominators
    return lambda mu,nu: (N*g(mu)*N*g(nu)*N, 3)
def two_gluon(N, a, b, c, d):
    """S2 = (g/2)^2 G_{b a} G_{d c}  i X^-1 g^a d^b [X^-1 g^c X^-1 g^d X^-1]; returns (chain, #den)."""
    return (N*g(a)*N*g(b)*N*g(c)*N*g(d)*N + N*g(a)*N*g(c)*N*g(b)*N*g(d)*N + N*g(a)*N*g(c)*N*g(d)*N*g(b)*N) * (-i_), 5

# ---------- tree-level (condensate) pieces: rational functions of p^2 -> Borel -------------------------------------
B, Ms, ms, s, x, P2 = sp.symbols('B M_Q m_q s x p2', positive=True)
def to_sym(poly):
    return sp.sympify(poly.as_expr(sp.Symbol('kk'),sp.Symbol('kp'),sp.Symbol('ke'),P2,Ms,ms,sp.Symbol('nk'),sp.Symbol('np1')))
def borel_rational(num, n):
    """num(p2)/(p2-M^2)^n -> Borel transform, with B[1/(s-p2)^j] = exp(-s/B)/((j-1)! B^(j-1)); polynomials drop."""
    t = sp.Symbol('t')                                       # t = M^2 - p2
    N = sp.Poly(sp.expand(num.subs(P2, Ms**2 - t)), t)
    out = 0
    for (j,), c in N.terms():
        q = n - j
        if q > 0: out += (-1)**n*c/(sp.factorial(q-1)*B**(q-1))
    return sp.factor(sp.expand(out))*sp.exp(-Ms**2/B)

# ---------- one-loop pieces with denominators (k^2-M^2)^a ((k-p)^2-m^2)^b --------------------------------------------
def dfact(n): return 1 if n <= 0 else n*dfact(n-2)
def loop_borel(num, a, b):
    """int d^4k/(2pi)^4 num/(D1^a D2^b) -> list of (coeff(x,M,m), power of B) times exp(-s_x/B), divided by i/(16 pi^2)."""
    n = a+b; y = 1-x
    out = {}
    L = sp.Symbol('L'); D = sp.Symbol('D')                   # L=l^2, D=Delta
    A = x*Ms**2 + y*ms**2
    acc = {}
    for (ekk,ekp,eke,epp,eM,em,_n1,_n2), c in num.terms():
        c = sp.sympify(QQ_I.to_sympy(c))
        # k = l + y p : k^2 = L + 2y(l.p) + y^2 p2 ; k.p = (l.p) + y p2 ; k.e = l.e
        for u in range(ekk+1):
            for v in range(ekk-u+1):
                w = ekk-u-v                                  # L^u (2y l.p)^v (y^2 p2)^w
                mult = sp.Integer(factorial(ekk))/(factorial(u)*factorial(v)*factorial(w))
                for z in range(ekp+1):                       # (l.p)^z (y p2)^(ekp-z)
                    np_, ne = v+z, eke
                    if np_%2 or ne%2: continue
                    h = (np_+ne)//2; r = u+h
                    den = 1
                    for q in range(h): den *= 4+2*q
                    avg = sp.Rational(dfact(np_-1)*dfact(ne-1)*(-1)**(ne//2), den)
                    pw = w + (ekp-z) + np_//2 + epp
                    co = c*mult*sp.binomial(ekp,z)*2**v*y**(v+2*w+ekp-z)*avg*Ms**eM*ms**em
                    acc[(r,pw)] = acc.get((r,pw),0) + co
    for (r,pw), co in acc.items():
        q = n-r-2
        if q < 1: raise ValueError("UV-sensitive term: needs dimensional regularisation")
        pref = sp.Rational((-1)**(n-r)*factorial(r+1)*factorial(q-1), factorial(a-1)*factorial(b-1))*x**(a-1)*y**(b-1)
        for j in range(pw+1):                                # p2 = (A-Delta)/(x y)
            Q = q-j
            if Q < 1: continue
            term = pref*co*sp.binomial(pw,j)*(-1)**j*A**(pw-j)/(x*y)**pw/((x*y)**Q*sp.factorial(Q-1))
            out[Q-1] = out.get(Q-1,0) + term
    return {k:sp.together(v) for k,v in out.items()}
