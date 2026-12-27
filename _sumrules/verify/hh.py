"""Equal-mass QQbar: NLO spectral functions (pole mass), gluon condensate from the engine with exact masses."""
import sys, pathlib; sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[2]))
import mpmath as mp, sympy as sp
from sumrulelab import TwoPoint
from sumrulelab.engine import x,Ms,ms
CF=mp.mpf(4)/3; Li=lambda z:mp.polylog(2,z).real
def dV(v):   # R1/R0 in units CF as/pi
    p=(1-v)/(1+v)
    br=(1+v*v)*(3-v*v)/2*(2*Li(p)+Li(p*p)+mp.log(p)*(2*mp.log(1-p)+mp.log(1+p)))-v*(3-v*v)*(2*mp.log(1-p)+mp.log(1+p))-(1-v)*(33-39*v-17*v**2+7*v**3)/16*mp.log(p)+3*v*(5-3*v*v)/8
    return br/(v*(3-v*v)/2)
def dP(b):   # Drees-Hikasa Delta_A
    lb=mp.log((1+b)/(1-b))
    A=(1+b*b)*(4*Li((1-b)/(1+b))+2*Li(-(1-b)/(1+b))-3*lb*mp.log(2/(1+b))-2*lb*mp.log(b))-3*b*mp.log(4/(1-b*b))-4*b*mp.log(b)
    return A/b+(19+2*b*b+3*b**4)*lb/(16*b)+mp.mpf(3)/8*(7-b*b)
def dS(b):
    lb=mp.log((1+b)/(1-b))
    A=(1+b*b)*(4*Li((1-b)/(1+b))+2*Li(-(1-b)/(1+b))-3*lb*mp.log(2/(1+b))-2*lb*mp.log(b))-3*b*mp.log(4/(1-b*b))-4*b*mp.log(b)
    return A/b+(3+34*b*b-13*b**4)*lb/(16*b**3)+3*(7*b*b-1)/(8*b*b)
if __name__=='__main__':
    for n,f,c,hi in (('V',dV,4,.75),('P',dP,3,None),('S',dS,None,None)):
        v=mp.mpf('1e-5'); print(n,'v->0: pi^2/2v - f =',mp.nstr(mp.pi**2/2/v-f(v),8),'(expect',c,') v->1:',mp.nstr(f(1-mp.mpf('1e-9'))-(0 if n=='V' else 1.5*mp.log((1-(1-mp.mpf('1e-9'))**2)/4)),8),'expect',.75 if n=='V' else 2.25)
    # moments: Pi = 3/(16pi^2) sum C_n (q^2/4m^2)^n, MSbar at mu=m : C = C0 + as/pi C1
    m=mp.mpf(1)
    RV=lambda v:3*v*(3-v*v)/2      # rho_V = s RV/(12 pi^2)
    def mom(n,r0,d):   # int ds r0 (1+as CF/pi d)/s^(n+1)
        g=lambda v,w:r0(v)*w*(1-v*v)**(n-1)*2*v/4**n     # s=4/(1-v^2), ds/s^(n+1)
        a=mp.quad(lambda v:g(v,1),[0,.5,1]); b=mp.quad(lambda v:g(v,CF*d(v)),[0,.1,.5,.9,.99,1]); 
        return a,b-2*n*a*mp.mpf(4)/3      # MSbar: m_pole=m(1+4/3 as/pi), moment ~ m^(-2n)
    for n in (1,2,3):
        a,b=mom(n,RV,dV); k=mp.mpf(4)**n*mp.mpf(4)/9*1; print('V n',n,mp.nstr(a*k,7),mp.nstr(b*k,7),'known 1.0667,2.5547 | .4571,1.1096 | .2709,.5194')
    # P: current 2m j5, rho_P=3 s v (4 m^2)/(8pi^2) -> normalise to C0^p with q^2 factored
    for n in (1,2,3):
        a,b=mom(n,lambda v:3*v,dP); 
        # pole->MSbar for m^2 * m^(-2n): handled as normalised to j5^2 with MSbar m^2: total power of rho/(4m^2): Yukawa pole mass^2 -> m^2(1+8/3)
        b=b+2*a*mp.mpf(4)/3; k=mp.mpf(4)**n*mp.mpf(2)/3*mp.mpf(2)/3; print('P n',n,mp.nstr(a*k,7),mp.nstr(b*k,7),'ratio C1/C0',mp.nstr(b/a,7),' known 3.1111/1.3333=2.3333, 2.0642/.5333=3.8704, 1.2117/.3048=3.9757')
    # gluon condensate, V equal masses: moments vs SVZ
    T=TwoPoint('V'); dg,pf=T.gg_diagrams(); tot={}
    for d in dg.values():
        for q,e in d.items(): tot[q]=tot.get(q,0)+e
    print('GG expression sizes (equal mass):',{q:len(str(sp.factor(e.subs(ms,Ms)))) for q,e in tot.items()},' general:',{q:len(str(sp.factor(e))) for q,e in tot.items()})
    f={q:sp.lambdify(x,sp.factor(e.subs({ms:1,Ms:1})),'mpmath') for q,e in tot.items()}
    for n in (1,2,3,4):
        # int dT T^n/n! Pihat(T); term B^-q e^{-T s_x} -> (n+q)!/n! / s_x^(n+q+1)
        val=mp.quad(lambda X:sum(fn(X)*mp.factorial(n+1+q)/mp.factorial(n+1)*(X*(1-X))**(n+q+2) for q,fn in f.items()),[0,.5,1])*pf.p/pf.q
        r0=mom(n,RV,dV)[0]/(12*mp.pi**2)
        phi=4*mp.pi**2/9/16
        print('V GG n',n,'engine/pert',mp.nstr(val/r0/phi,9),' SVZ -(n+3)!/((n-1)!(2n+5)) =',mp.nstr(-mp.factorial(n+3)/mp.factorial(n-1)/(2*n+5),9))
