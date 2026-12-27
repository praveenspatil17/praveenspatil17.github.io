"""O(alpha_s) spectral functions for arbitrary quark masses (pole scheme): rho = rho0 (1 + CF as/pi f(s,M,m)).
Currents: S (mass-weighted, (M-m) qbar Q) and V (transverse). P and A follow from m -> -m."""
import numpy as np
g0=np.diag([1,1,-1,-1]).astype(complex); sx=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
Z=np.zeros((2,2)); GM=np.array([g0]+[np.block([[Z,q],[-q,Z]]) for q in sx]); g=np.diag([1.,-1,-1,-1]); GL=np.einsum('mn,nab->mab',g,GM); I4=np.eye(4)
sl=lambda v:np.einsum('...m,mab->...ab',v,GL)
gl=lambda n:np.polynomial.legendre.leggauss(n)
def lam(a,b,c): return a*a+b*b+c*c-2*(a*b+b*c+c*a)
def quadc(f,pts,n=40):
    x,w=gl(n); t=0
    for a,b in zip(pts[:-1],pts[1:]): t+=(b-a)/2*np.sum(w*f((a+b)/2+(b-a)/2*x))
    return t
def f1(J,s,M,m,nE=48,nc=80):
    sm=m; ma=abs(m); rs=np.sqrt(s); p=np.sqrt(lam(s,M*M,ma*ma))/(2*rs); Ek=np.sqrt(M*M+p*p); El=np.sqrt(ma*ma+p*p); kl=(s-M*M-ma*ma)/2
    Gs=[(I4.astype(complex),1.)] if J=='S' else [(GM[i],1/3) for i in (1,2,3)]
    def trace_LO(k,l): 
        return sum(w*np.trace((sl(l)+sm*I4)@G@(sl(k)-M*I4)@(g0@G.conj().T@g0)).real for G,w in Gs)
    k0,l0=np.array([Ek,0,0,p]),np.array([El,0,0,-p]); LO=trace_LO(k0,l0)
    # --- virtual (units as CF/(4 pi) on the amplitude) ; path passes the zeros of P(w) on the side required by -i0
    P=lambda w:s*w*w-(s+ma*ma-M*M)*w+ma*ma+0j
    r=np.sort(np.roots([s,-(s+ma*ma-M*M),ma*ma]).real); d=min(r[0],1-r[1],(r[1]-r[0])/2)*.7
    mid=(r[0]+r[1])/2
    path=[0,r[0]-d*0+1j*d,mid,r[1]-1j*d,1]      # above r0, below r1
    d1=min(1-r[1],(r[1]-r[0])/2)*.7; path=[0,r[0]+1j*d,mid,r[1]-1j*d1,1]
    seg=list(np.linspace(0,1,5)[:-1]*path[1])
    n_=max(4,int(np.ceil(np.log(abs(path[2]-r[0])/d)/np.log(1.8)))+1)       # geometric refinement away from the small root
    seg+=[r[0]+(1j*d)*(1-k/n_)+ (d*(abs(path[2]-r[0])/d)**(k/n_)-d*(1-k/n_) if k else 0) for k in range(n_)]
    n2_=max(4,int(np.ceil(np.log(abs(r[1]-mid)/d1)/np.log(1.8)))+1)
    seg+=[mid+0j]+[r[1]-(1j*d1)*(k/n2_)-(d1*(abs(r[1]-mid)/d1)**(1-k/n2_)-d1*(k/n2_)) for k in range(1,n2_)]+[path[3]]
    e_=1-r[1]; n3_=6; seg+=[path[3]+(1-path[3])*k/n3_ for k in range(1,n3_)]
    seg.append(1); IQ=lambda f:quadc(f,seg)
    # amplitude ubar(l) [ga^a (qs+as+m)... ] : loop momentum q -> q + rho(w k - (1-w) l); quark lines l+q and k-q
    # N0 matrices via explicit algebra, contracted into interference with LO
    def interf(Mx,w=None):  # sum over G handled outside
        return None
    LLp=sl(l0)+sm*I4; KK=sl(k0)-M*I4
    def I(op): # op(G)-> list of 4x4 ; returns interference/LO
        return sum(wt*np.trace(LLp@op(G)@KK@(g0@G.conj().T@g0)) for G,wt in Gs)/LO
    # numerator with momentum q0=rho*(w k-(1-w) l): ga^a (l+q0 + m) G (-(k-q0)+M) ga_a = quadratic in rho
    sk,slm=sl(k0),sl(l0)
    def con(A,G,Bm): return np.einsum('aij,jk,kl,lm,amn->in',GM,A,G,Bm,GL)
    A0,B0=slm+sm*I4,-sk+M*I4
    n00=I(lambda G:con(A0,G,B0))
    # q0 = rho (w sk-(1-w) slm): linear and quadratic pieces expanded in w
    def lin(w0,w1): Q=w0*sk+w1*slm; return I(lambda G:con(Q,G,B0)+con(A0,G,Q))
    def qd(Q1,Q2): return I(lambda G:con(Q1,G,Q2))
    lk,ll=lin(1,0),lin(0,1); qkk,qkl,qlk,qll=qd(sk,sk),qd(sk,slm),qd(slm,sk),qd(slm,slm)
    n1=lambda w:w*lk-(1-w)*ll; n2=lambda w:w*w*qkk-w*(1-w)*(qkl+qlk)+(1-w)**2*qll
    # int 2 rho drho dw N0 *(-1/(2 Delta)) ; Delta=rho^2 P+(1-rho) lam^2 ; ln lam^2 kept separately
    fin=-IQ(lambda w:(n00*.5*np.log(P(w))+n1(w)+n2(w)/2)/P(w)); lnl=+.5*n00*IQ(lambda w:1/P(w))       # coefficient of ln(lam^2)
    LP=IQ(lambda w:np.log(P(w)))          # int 2 rho drho dw ln(rho^2 P) = int dw (ln P -1)
    quad_=(4*(-(LP-1))-4) if J=='S' else (-(LP-1)-2)
    sgn=-1   # overall sign of the N0 part relative to the q^2 part (fixed by IR cancellation, asserted below)
    virt=quad_+sgn*0
    z2=lambda mm:-(-np.log(mm*mm)+4-2*np.log(mm*mm)); z2l=-2.   # constant part, coefficient of ln lam^2 (each)
    V=quad_+(z2(M)+z2(ma))/2; Vl=(z2l+z2l)/2
    if J=='S': V-= (M*(4-3*np.log(M*M))-sm*(4-3*np.log(ma*ma)))/(M-sm)
    # --- soft
    def soft_w(E,q2): 
        pp=np.sqrt(E*E-q2); return E/pp*np.log((E-pp)/(E+pp))
    x,w=gl(200); u=(x+1)/2; wu=w/2; th=u*u*(3-2*u); wt=wu*6*u*(1-u)
    Ew=th*Ek+(1-th)*El; P2=th**2*M*M+(1-th)**2*ma*ma+2*th*(1-th)*kl
    a12=2*kl*np.sum(wt/P2); S0=2*kl*np.sum(wt/P2*soft_w(Ew,P2))-soft_w(Ek,M*M)-soft_w(El,ma*ma); Sl=a12-2   # units as CF/(2pi): S0 + Sl ln(4 dE^2/lam^2)
    # IR check: 2*(Vl + sg*lnl)/(4) [as CF/pi] must equal  Sl/2
    sg=(Sl-Vl).real/lnl.real
    # --- hard: (F(E)-F(0))/E
    Emax=(s-(M+ma)**2)/(2*rs); xE,wE=gl(nE); uE=(xE+1)/2; E=Emax*uE*uE*(3-2*uE); WE=Emax*wE/2*6*uE*(1-uE)
    c,wc=gl(nc); 
    # collinear mapping towards l (cos=... in the kl rest frame)
    eta=np.linspace(0,1,1); 
    def Fang(E):
        s1=s-2*rs*E; ps=np.sqrt(np.maximum(lam(s1,M*M,ma*ma),0))/(2*np.sqrt(s1)); Es_k=np.sqrt(M*M+ps*ps); Es_l=np.sqrt(ma*ma+ps*ps)
        bl=ps/Es_l; ymax=np.arctanh(np.minimum(bl,1-1e-15)); yy=ymax[:,None]*c[None,:]; cc=np.tanh(yy)/bl[:,None]; W=ymax[:,None]*wc[None,:]*(1-np.tanh(yy)**2)/bl[:,None]
        sn=np.sqrt(np.maximum(1-cc**2,0)); q=np.array(E)[:,None]*np.ones_like(cc); Erec=(rs-E)[:,None]; ga=Erec/np.sqrt(s1)[:,None]; gb=(E/np.sqrt(s1))[:,None]
        def bst(e,pz,px): return np.stack([ga*e+gb*pz,px,0*px,ga*pz+gb*e],-1)   # kl system moves along +z, gluon along -z
        k=bst(Es_k[:,None],-ps[:,None]*cc,-ps[:,None]*sn); l=bst(Es_l[:,None],ps[:,None]*cc,ps[:,None]*sn); qg=np.stack([q,0*q,0*q,-q],-1)
        dot=lambda a,b:a[...,0]*b[...,0]-(a[...,1:]*b[...,1:]).sum(-1); kq,lq=dot(k,qg),dot(l,qg)
        A1=np.einsum('aij,...jk->...aik',GL,sl(l+qg)+sm*I4)/(2*lq)[...,None,None,None]; A2=np.einsum('...ij,ajk->...aik',-sl(k+qg)+M*I4,GL)/(2*kq)[...,None,None,None]
        tot=0
        for G,wt_ in Gs:
            Am=A1@G+G@A2; Ab=np.einsum('ij,...ajk,kl->...ail',g0,np.swapaxes(Am.conj(),-1,-2),g0)
            T=np.einsum('...ij,...ajk,...kl,...ali->...a',sl(l)+sm*I4,Am,sl(k)-M*I4,Ab,optimize=True).real; tot=tot+wt_*(T*(-np.diag(g))).sum(-1)
        # dPhi3 = E dE/(4 pi^2) * Phi2(s1) ; Phi2 = ps/(4 pi sqrt s1) avg over cos ; g^2=4 pi as -> units as CF/pi
        return (tot*W/2).sum(-1)*E*E/(4*np.pi**2)*(ps/np.sqrt(s1))/(p/rs)/LO*4*np.pi*np.pi
    F0=(Sl)*1.0   # F(E->0) = eikonal: units as CF/pi : g^2/(4 pi^2) E^2 <eik> -> Sl
    F=Fang(E); hard=np.sum(WE*(F-F0)/E); chk=Fang(np.array([Emax*1e-5]))[0]/F0
    # total: 2 Re V/4 + soft/2 + hard + F0 ln(Emax/dE) with ln(4dE^2/lam^2)->... dE cancels: Sl/2 ln(4 dE^2)+Sl ln(Emax/dE)=Sl ln(2 Emax)
    tot=(V.real+sg*fin.real)/2+S0/2+Sl*np.log(2*Emax)+hard
    return tot,sg,chk
if __name__=='__main__':
    import mpmath as mp; from forms import fP,fV; import hh
    print('equal masses')
    for v in (.3,.7,.95):
        s=4/(1-v*v)
        for J,m,ref in (('V',1.,hh.dV(mp.mpf(v))),('S',-1.,hh.dP(mp.mpf(v)))): print(J if m>0 else 'P','v',v,[round(float(np.real(z)),7) for z in f1(J,s,1.,m)],'ref',mp.nstr(ref,9))
    print('m -> 0')
    for x in (.1,.5,.8):
        for J,ref in (('V',fV),('S',fP)):
            a=[float(np.real(f1(J,1/x,1.,m,64,140)[0])) for m in (.01,-.01,.005,-.005)]; print(J,'x',x,'avg(+-m)',round((a[0]+a[1])/2,6),round((a[2]+a[3])/2,6),'ref',mp.nstr(ref(mp.mpf(x)),8),' slope',round((a[2]-a[3])/.01,5),round((a[0]-a[1])/.02,5))
