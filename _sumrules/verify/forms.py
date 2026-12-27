import mpmath as mp
mp.mp.dps=30
CF=mp.mpf(4)/3
# pole-mass scheme, massless light quark, x=M^2/s : rho = rho0 (1 + as CF/pi f)
def common(x): return 2*mp.polylog(2,x)+mp.log(x)*mp.log(1-x)+mp.mpf(3)/2*mp.log(x/(1-x))-mp.log(1-x)+x*mp.log((1-x)/x)-x/(1-x)*mp.log(x)
def fP(x): return mp.mpf(9)/4+common(x)
def fV(x): return mp.mpf(13)/4+common(x)+((3+x)*(1-x)*mp.log((1-x)/x)-2*x/(1-x)**2*mp.log(x)-5-2*x-2*x/(1-x))/(2+x)
rP0=lambda M,s:3*M**2/(8*mp.pi**2)*s*(1-M**2/s)**2
rV0=lambda M,s:s/(8*mp.pi**2)*(1-M**2/s)**2*(2+M**2/s)
# MSbar forms of arXiv:2011.11275 App. C : coefficient of alpha_s
def P1(M,s,mu):
    z=M**2/s; L=mp.log(mu**2/M**2); L1=mp.log(1-z); Lz=mp.log(z)
    br=mp.mpf(9)/2*(1-z)+2*(1-z)*(2*mp.polylog(2,z)+Lz*L1)+(3-z)*(1-2*z)*Lz-(1-z)*(5-2*z)*L1
    A=3*CF/(16*mp.pi**3)*M**2*s
    return A*(1-z)*br, A*(1-z)*(1-3*z)*(3*L+4)
def V1(M,s,mu):
    z=M**2/s; L=mp.log(mu**2/M**2); L1=mp.log(1-z); Lz=mp.log(z)
    return 3*CF/(16*mp.pi**3)*s*(1-mp.mpf(5)/2*z+mp.mpf(2)/3*z**2+mp.mpf(5)/6*z**3+mp.mpf(2)/3*(1-z)**2*(2+z)*(2*mp.polylog(2,z)+Lz*L1)+z*(-5-4*z+5*z**2)*Lz/3-(1-z)**2*(4+5*z)*L1/3), 3*CF/(16*mp.pi**3)*s*(-z*(1-z**2)*(3*L+4))
if __name__=='__main__':
    M,mu=mp.mpf(1),mp.mpf('1.3')
    for s in (1.2,2,5,20,200):
        s=mp.mpf(s); x=M**2/s; L=mp.log(mu**2/M**2); sh=CF/(4*mp.pi)*(4+3*L)  # M_pole = M(1+as*sh)
        out=[]
        for r0,f,one in ((rP0,fP,P1),(rV0,fV,V1)):
            pole=r0(M,s)*CF/mp.pi*f(x); conv=mp.diff(lambda t:r0(t,s),M)*M*sh
            a,b=one(M,s,mu); out+=[mp.nstr(pole/a,12),mp.nstr(conv/b,12)]
        print('s',mp.nstr(s,4),'P: nonlog ratio, mass-shift ratio | V:',out)
    print('x->0: CF fV ->',mp.nstr(CF*fV(mp.mpf(10)**-12),8),' CF(fP-3/2 ln x) ->',mp.nstr(CF*(fP(mp.mpf(10)**-12)-1.5*mp.log(mp.mpf(10)**-12)),8),'(expect 1 and 17/3-8/3=3)')
    print('x->1: fV-fP ->',mp.nstr(fV(1-mp.mpf(10)**-6)-fP(1-mp.mpf(10)**-6),8),'(HQET matching: -1)')
