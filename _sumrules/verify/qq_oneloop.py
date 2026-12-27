"""O(alpha_s) Wilson coefficient of <qbar q>, from the one-loop amplitude with a zero-momentum light quark, D dimensions, anticommuting g5."""
import sys, mpmath as mp
from functools import lru_cache
from sympy.polys.rings import ring
from sympy import QQ
mp.mp.dps=60
R,kk,kp,pp,M,D=ring("kk,kp,pp,M,D",QQ)
DOT={('k','k'):kk,('k','p'):kp,('p','p'):pp}; dot=lambda a,b:DOT[tuple(sorted((a,b)))]
@lru_cache(None)
def tr(ch):
    n=len(ch)
    if n==0: return R(1)          # normalised trace: Tr 1 = 1
    if n%2: return R(0)
    best=None
    for a in range(n):
        for b in range(a+1,n):
            if ch[a]==ch[b]:
                d=min(b-a,n-(b-a))
                if best is None or d<best[0]: best=(d,a,b)
    if best is None: return sum(((-1)**(j-1)*dot(ch[0],ch[j])*tr(ch[1:j]+ch[j+1:]) for j in range(1,n)),R(0))
    d,a,b=best; ch=ch[a:]+ch[:a] if b-a==d else ch[b:]+ch[:b]; s=ch[0]
    if d==1: return (dot(s,s) if s in 'kp' else D)*tr(ch[2:])
    y=ch[d-1]; out=-tr(ch[:d-1]+(s,y)+ch[d+1:]); rest=ch[:d-1]+ch[d+1:]
    if s in 'kp' and y in 'kp': return out+2*dot(s,y)*tr(rest)
    o,nw=(s,y) if s not in 'kp' else (y,s)
    return out+2*tr(tuple(nw if c==o else c for c in rest))
class C(dict):
    def __mul__(s,o):
        r=C()
        for a,x in s.items():
            for b,y in o.items(): r[a+b]=r.get(a+b,R(0))+x*y
        return r
    def tr(s): return sum((c*tr(k) for k,c in s.items()),R(0))
G=lambda *a:C({a:R(1)}); S=lambda *v:C({**{(x,):R(1) for x in v},():M})
def J(a,b,P2,m,Dv):   # int d^Dk/(i pi^{D/2}) 1/((k^2)^a ((k+p)^2-m^2)^b)
    if b<=0: return mp.mpf(0)
    return (-1)**(a+b)*mp.gamma(a+b-Dv/2)*mp.gamma(Dv/2-a)/(mp.gamma(b)*mp.gamma(Dv/2))*m**(Dv-2*a-2*b)*mp.hyp2f1(a,a+b-Dv/2,Dv/2,P2/m**2)
def integ(num,a,b,P2,m,Dv):  # num(kk,kp,pp,M,D)/((k^2)^a((k+p)^2-M^2)^b)
    tot=mp.mpf(0)
    for (e1,e2,e3,e4,e5),c in num.terms():
        c=mp.mpf(c.numerator)/c.denominator*P2**e3*m**e4*Dv**e5
        # k.p=(d2-d1-P2+m^2)/2 ; k^2=d1
        for i in range(e2+1):
            for j in range(e2-i+1):
                w=e2-i-j; mult=mp.factorial(e2)/(mp.factorial(i)*mp.factorial(j)*mp.factorial(w))
                tot+=c*mult*(-1)**j*(m**2-P2)**w/mp.mpf(2)**e2*J(a-e1-j,b-i,P2,m,Dv)
    return tot
def coeff(kind,P2,m,mu,eps):
    """C1/C0-type quantity: returns (tree, one-loop/(as CF/(4 pi))) in units where Pi = coefficient * <qbar q>, up to a common factor."""
    Dv=4-2*eps
    # light quark: ubar(0) Gam S_Q(p+k) Gambar u(0); chirality lets P be computed as S with M -> -M sign : use S and V
    if kind=='S': Gm,Gb,pr=C({():R(1)}),C({():R(1)}),None
    else: Gm,Gb=G('v'),G('v')
    def proj(chain):  # V: transverse part Pi_T with Pi_munu=(-g+pp/p2)Pi_T+...  -> -(g^{mn}-p^m p^n/p^2)/(D-1)
        if kind=='S': return [(chain(Gm,Gb).tr(),1)]
        return [(chain(G('v'),G('v')).tr(),-1/(Dv-1)),(chain(G('p'),G('p')).tr(),1/((Dv-1)*P2))]
    d0=P2-m**2
    def ev(t,a,b,extra=0): return integ(t,a,b,P2,m,Dv)/d0**extra
    num=lambda t: sum(mp.mpf(c.numerator)/c.denominator*P2**e[2]*m**e[3]*Dv**e[4] for e,c in t.terms())
    tree=sum(num(t)*w for t,w in proj(lambda A,B:A*S('p')*B))/d0
    # each loop: (-i)^.. common factor: g^2 CF int d^Dk/(2pi)^D 1/k^2 ... = as CF/(4pi) * int/(i pi^{D/2}) * sign ; Feynman gauge
    pref=(4*mp.pi)**eps*mp.gamma(1)  # removed below through MSbar factor
    ms=(mu**2*mp.exp(mp.euler))**eps
    box =sum(ev(t,3,1)*w for t,w in proj(lambda A,B:G('a','k')*A*S('p','k')*B*G('k','a')))
    v1  =sum(ev(t,2,1,1)*w for t,w in proj(lambda A,B:G('a','k')*A*S('p','k')*G('a')*S('p')*B))
    v2  =sum(ev(t,2,1,1)*w for t,w in proj(lambda A,B:A*S('p')*G('a')*S('p','k')*B*G('k','a')))
    se  =sum(ev(t,1,1,2)*w for t,w in proj(lambda A,B:A*S('p')*G('a')*S('p','k')*G('a')*S('p')*B))
    loop=-ms*(box+v1+v2+se)*(-1)     # sign fixed by gauge/UV-pole test below
    # mass counterterm: bare mass M0 = M(1 - 3 as CF/(4 pi eps)); d tree/dM
    def tr_m(mm): return sum(sum(mp.mpf(c.numerator)/c.denominator*P2**e[2]*mm**e[3]*Dv**e[4] for e,c in t.terms())*w for t,w in proj(lambda A,B:A*S('p')*B))/(P2-mm**2)
    ct=mp.diff(tr_m,m)*m*(-3/eps)
    if kind=='S': ct+=2*tree*(-3/eps)      # current M*qbar Q is RG invariant: factor M0^2/M^2
    ct-=tree*(-3/eps)                      # C = A / Z_m from (qbar q)_ren = Z_m (qbar q)_bare
    return tree,loop+ct,loop
if __name__=='__main__':
    P2,m,mu=mp.mpf('-0.7'),mp.mpf(1),mp.mpf('1.3')
    for kind in 'SV':
        for e in ('1e-6','1e-8'):
            t,l,b=coeff(kind,P2,m,mu,mp.mpf(e)); print(kind,e,'tree',mp.nstr(t,8),'finite?',mp.nstr(l,12),'bare*eps',mp.nstr(b*mp.mpf(e),10),'needed',mp.nstr((b-l)*mp.mpf(e),10))
