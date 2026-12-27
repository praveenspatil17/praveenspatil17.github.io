"""Tabulate the numerical O(alpha_s) functions of genmass.py for the package and the web page."""
import numpy as np, json
from multiprocessing import Pool
import genmass as G
def cheb(n,a,b): return (a+b)/2+(b-a)/2*np.cos(np.pi*(np.arange(n)+.5)/n)
def fS1(s,M,m): return float(np.real(G.f1('S',s,M,m,48,100)[0]))
def fV1(s,M,m): return float(np.real(G.f1('V',s,M,m,48,100)[0]))
def fhh(a):
    J,v,r=a; s=(1+r)**2/(1-v*v)
    if J=='V': return v*fV1(s,1.,r)
    if J=='A': return v*fV1(s,1.,-r)
    if J=='P': return v*fS1(s,1.,-r)
    rr=r if r<.999 else 1.
    if rr==1.:   # current m Qbar Q instead of (M-m) Qbar Q: undo the (0/0) counterterm analytically
        e=1e-4; return v*(fS1((2-e)**2/(1-v*v),1.,1-e)+fS1((2+e)**2/(1-v*v),1.,1+e))/2
    return v*fS1(s,1.,r)
def fA(a):       # linear coefficient in r=m/M, after removing B(x) ln r
    J,x=a; s=1/x; f=fV1 if J=='V' else fS1
    B0=(6/((s-1)*(2+x)) if J=='V' else -2/(s-1)*1.0)
    # LO logarithmic slope d ln rho0/dr at r=0 ; S: (M-m)^2 (s-(M+m)^2) sqrt(lam): -2 -2/(s-1)
    if J=='S': B0=-2-2/(s-1)
    out=[]
    for r in (.004*min(1,(1-x)*4),.008*min(1,(1-x)*4)):
        out.append((f(s,1.,r)-f(s,1.,-r))/(2*r)-1.5*B0*np.log(r))
    return (out[0]*4-out[1])/3 if True else out[0]
if __name__=='__main__':
    n=18; vs=cheb(n,0.02,0.98); rs=cheb(5,.15,.40)
    with Pool(2) as p:
        T={'v':vs.tolist(),'r':rs.tolist(),'eq':{},'bc':{}}
        for J in 'PSVA':
            T['eq'][J]=p.map(fhh,[(J,v,1.) for v in vs]); T['bc'][J]=[p.map(fhh,[(J,v,r) for v in vs]) for r in rs]
        xs=cheb(24,.02,.97); T['x']=xs.tolist()
        for J in 'VS': T['A'+J]=[a*(1-x) for a,x in zip(p.map(fA,[(J,x) for x in xs]),xs)]
    json.dump(T,open('tables.json','w'))
    import mpmath as mp, hh
    print('eq V',max(abs(a/v-float(hh.dV(mp.mpf(v)))) for a,v in zip(T['eq']['V'],vs)),'P',max(abs(a/v-float(hh.dP(mp.mpf(v)))) for a,v in zip(T['eq']['P'],vs)),'S',max(abs(a/v-float(hh.dS(mp.mpf(v)))) for a,v in zip(T['eq']['S'],vs)))
    print('AV(1-x)',[round(z,3) for z in T['AV']]); print('AS(1-x)',[round(z,3) for z in T['AS']])
