from qq_oneloop import *
m=mp.mpf(1)
for P2,mu in ((mp.mpf('-0.7'),mp.mpf('1.3')),(mp.mpf('-3.1'),mp.mpf('0.8')),(mp.mpf('0.4'),mp.mpf(2))):
    L=mp.log(mu**2/m**2); e=mp.mpf('1e-14'); X=m**2-P2
    _,s,_=coeff('S',P2,m,mu,e)
    exp_=2*m*((3*L+4)*m**2/X**2-(7+3*L)/X-3*mp.log(1-P2/m**2)/P2)
    t,v,_=coeff('V',P2,m,mu,e)
    I=mp.quad(lambda s_:1/(s_**2*(s_-P2)),[m**2,2,10,mp.inf])*m**2
    base=m*2*(1/X-(3*L+4)*m**2/X**2)      # sign: V tree here is +m/(X)
    sg=mp.sign(t)
    kap=(v*sg-base)/(2*m*I)
    print('P: direct/formula',mp.nstr(s/exp_,14),' V: kappa =',mp.nstr(kap,14),' tree',mp.nstr(t*X,6))
