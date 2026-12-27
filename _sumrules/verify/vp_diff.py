"""Independent numerical O(alpha_s): f_V - f_P (massless light quark, pole mass) from one-loop form factors + real gluon emission."""
import numpy as np, mpmath as mp
from forms import fP,fV,CF
g0=np.diag([1,1,-1,-1]).astype(complex); sx=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
Z=np.zeros((2,2)); GM=np.array([g0]+[np.block([[Z,q],[-q,Z]]) for q in sx]); g=np.diag([1.,-1,-1,-1]); GL=np.einsum('mn,nab->mab',g,GM)
sl=lambda v:np.einsum('...m,mab->...ab',v,GL); I4=np.eye(4)
g5=1j*GM[0]@GM[1]@GM[2]@GM[3]
def real(s,M,n=60):
    """int dPhi3 sum|A|^2 /(LO int) for V_T and M*P, minus nothing: returns difference of ratios (finite) in units as CF/pi"""
    # x_i=2E_i/sqrt s ; k=(E1) heavy, l light, q gluon. Dalitz variables y=(l+q)^2/s , w=2k.q/s
    r=M*M/s; xg,wg=np.polynomial.legendre.leggauss(n); u=(xg+1)/2; wu=wg/2
    # y in (0,(1-sqrt r)^2); for given y: heavy recoils against (lq) with mass^2 y s ; angle c in lq frame
    ym=(1-np.sqrt(r))**2; Y=ym*u**2; WY=ym*2*u*wu; c=xg; wc=wg
    yy,cc=np.meshgrid(Y,c,indexing='ij'); W=np.outer(WY,wc)
    rs=np.sqrt(s); m2=yy*s; pk=np.sqrt((s-(M+np.sqrt(m2))**2)*(s-(M-np.sqrt(m2))**2))/(2*rs); Ek=np.sqrt(M*M+pk**2); Eq=np.sqrt(m2+pk**2)
    k=np.stack([Ek,0*Ek,0*Ek,pk],-1); e=np.sqrt(m2)/2; sc=np.sqrt(1-cc**2)
    def boost(sgn):
        px,pz,E=sgn*e*sc,sgn*e*cc,e; ga=Eq/np.sqrt(m2); be=pk/np.sqrt(m2)
        return np.stack([ga*E-be*pz,px,0*px,ga*pz-be*E],-1)
    l,q=boost(1),boost(-1); P=np.array([rs,0,0,0.])
    dot=lambda a,b:a[...,0]*b[...,0]-(a[...,1:]*b[...,1:]).sum(-1)
    kq,lq=dot(k,q),dot(l,q)
    # amplitude ubar(l)[ ga (l+q)slash/(2lq) G + G (-(k+q)slash+M)/(2kq) ga ] v(k)   (quark l, antiquark-like heavy line k)
    A1=np.einsum('aij,...jk->...aik',GL,sl(l+q))/(2*lq)[...,None,None,None]
    A2=np.einsum('...ij,ajk->...aik',(-sl(k+q)+M*I4),GL)/(2*kq)[...,None,None,None]
    def sq(Gs):
        tot=0
        for Gm,wt in Gs:
            Gb=g0@Gm.conj().T@g0
            Am=A1@Gm+Gm@A2
            Ab=np.einsum('ij,...kj,kl->...il',g0,Am.conj(),g0)  # gamma0 A^dagger gamma0 (indices: transpose)
            Ab=np.einsum('ij,...ajk,kl->...ail',g0,np.swapaxes(Am.conj(),-1,-2),g0)
            T=np.einsum('...ij,...ajk,...kl,...ali->...a',sl(l),Am,sl(k)-M*I4,Ab).real
            tot=tot+wt*(T*(-np.diag(g))).sum(-1)      # sum_pol -> -g_{aa}
        return tot
    # LO squared matrix elements
    l0=(s-M*M)/(2*rs); K=np.array([np.sqrt(M*M+l0**2),0,0,l0]); LL=np.array([l0,0,0,-l0])
    def lo(Gs):
        return sum(wt*np.trace(sl(LL)@Gm@(sl(K)-M*I4)@(g0@Gm.conj().T@g0)).real for Gm,wt in Gs)
    VT=[(GM[i],1/3) for i in (1,2,3)]; PS=[(1j*g5,1.)]
    # phase space: dPhi3 = dm2/(2pi) Phi2(s;k,lq) Phi2(m2;l,q); Phi2=|p|/(4pi rs) (angle avg)
    dps=s*W/2/(2*np.pi)*(pk/(4*np.pi*rs))*(1/(8*np.pi)); phi2=l0/(4*np.pi*rs)
    rat=lambda Gs: sq(Gs)/lo(Gs)
    diff=(dps*(rat(VT)-rat(PS))).sum()/phi2
    return diff*4*np.pi*np.pi      # g^2=4 pi as ; units as CF/pi
def virt(s,M):
    """2Re difference of form factors V_T - P. Vertex: ubar(l)[ga^m F1 + k^m F2/M + l^m F3/M]v(k); F2,F3 finite; by Feynman parameters + principal value"""
    # numerator algebra done numerically: int d^4q/(i pi^2) ga^a (l+q)slash ga^m (-(k-q)slash+M) ga_a /(q^2 (q+l)^2 ((q-k)^2-M^2))
    # after shift q -> q - y l + x k ; Delta = x^2 M^2 - ... ; non-ga^m structures come from the q^0 part only
    P2=s
    sg=mp.mpf(s); m=mp.mpf(M); lk=(sg-m*m)/2
    # Delta(x,y)=(-y l + x k)^2 = x^2 M^2 - 2xy l.k ; int 2 dx dy * N0/(-2... ) with int d^4q/(i pi^2) 1/(q^2-D)^3 = -1/(2 D)
    # N0 = ga^a [(1-y)l + x k]slash ga^m [-(1-x)k - y l]slash + M] ga_a, between ubar(l) and v(k) (kslash v = -M v, ubar lslash = 0)
    # 4D: ga^a a ga^m b ga_a = -2 b ga^m a ; ga^a a ga^m ga_a = 4 a^m
    # a=(1-y)l+x k ; b=-(1-x)k-y l
    # -2 b ga^m a : b->-(1-x)kslash (ubar l=0) ; a-> (1-y)lslash - x M
    # kslash ga^m = 2k^m - ga^m kslash ; ga^m lslash = 2 l^m - lslash ga^m->... reduce below
    # coefficients of k^m, l^m (mass M units):
    # T1=2(1-x)[ kslash ga^m ((1-y) lslash - x M) ]
    #  kslash ga^m lslash v = kslash(2l^m - lslash ga^m) = 2l^m kslash - (2k.l - lslash kslash)ga^m -> 2 l^m(-M) - 2k.l ga^m   (ubar lslash=0)
    #  kslash ga^m v = 2k^m - ga^m kslash -> 2k^m + M ga^m
    # => k^m: 2(1-x)(-x M)*2 ; l^m: 2(1-x)(1-y)(-2M)
    # T2= M*4 a^m : k^m: 4Mx ; l^m: 4M(1-y)
    ck=lambda x,y: -4*x*(1-x)*m+4*m*x
    cl=lambda x,y: -4*(1-x)*(1-y)*m+4*m*(1-y)
    # integrate y in (0,1-x): 1/D with D = x(x M^2 - 2 y lk): PV/real part analytically in y
    def yint(x,p0,p1):  # Re int_0^{1-x} (p0+p1 y)/(x(xM^2-2 y lk)) dy
        A=x*m*m; Bc=2*lk; Y=1-x
        L=mp.log(abs((A-Bc*Y)/A)); return (-(p0+p1*A/Bc)*L/Bc-p1*Y/Bc)/x
    f2=mp.quad(lambda x:yint(x,ck(x,0),0),[0,m*m*0+2*lk/(2*lk+m*m),1])
    f3=mp.quad(lambda x:yint(x,cl(x,0),cl(x,1)-cl(x,0)),[0,2*lk/(2*lk+m*m),1])
    # vertex = g^2 CF * (-i)(...)... = as CF/(4 pi) * S * int 2dxdy * N0*(-1/(2D)) ; S fixed by HQET limit test
    return f2,f3,lk
if __name__=='__main__':
    for x in (0.1,0.3,0.6,0.85):
        s=1.0; M=np.sqrt(x); R1,R2=real(s,M,60),real(s,M,120)
        f2,f3,lk=virt(s,M); F2,F3=f2*M,f3*M       # in units as CF/(4pi), up to sign S
        # V_T: |F1 eslash + (e.k)(F2-F3)/M|^2 averaged ; P via Ward identity: F1 - [(s+M^2)F2+(s-M^2)F3]/(2M^2)
        # interference for V_T: 2 Re (F2-F3)/M * sum_e (e.k) Tr[lslash eslash (kslash-M)]/LO
        p=(s-x)/2; lo=4*(p*(1)+0)       # avg over e: Tr[l e k e*]= 4(2 (e.l)(e.k*)+l.k) , (e.l)(e.k)=-|p|^2/3
        k3=(s-x)**2/(4*s)/3; LO=4*(-2*k3+(s-x)/2)
        LO=4*((s-x)/2-2*k3)           # e.l e.k = -|p|^2 c^2 for a spatial polarisation
        inter=4*k3*float(F2-F3)       # sum_e (e.k)Tr[lslash (kslash-M) eslash]/M
        dV=2*inter/LO; dP=-2*float((s+x)*F2+(s-x)*F3)/(2*x)
        tgt=float(fV(mp.mpf(x))-fP(mp.mpf(x)))
        print('x',x,'real diff',round(R1,6),round(R2,6),'| virtual V',round(dV/4,6),'P',round(dP/4,6),'| target',round(tgt,6),'| real+virtual',round(R2-(dV-dP)/4,6))
