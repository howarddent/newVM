import numpy as np, scipy.linalg as sl, sys, time
from proto import exact, T
from kte import build
def lawson(N,al,dt):
    x,M1,M3=build(N,al); ns=int(round(T/dt)); dt=T/ns; E=sl.expm(-dt/2*M3); u=exact(x,0)
    fc=lambda u:-6*u*(M1@u)
    with np.errstate(all='ignore'):
        for i in range(ns):
            a=fc(u); Eu=E@u; b=fc(E@(u+dt/2*a)); c=fc(Eu+dt/2*b); d=fc(E@(Eu+dt*c))
            u=E@(Eu+dt/6*(E@a)+dt/3*(b+c))+dt/6*d
    return abs(u-exact(x,T)).max() if np.isfinite(u).all() else np.inf
def explicit(N,al):
    x,M1,M3=build(N,al); rho=abs(np.linalg.eigvals(M3)).max(); dt=0.9*2.78/rho; ns=int(np.ceil(T/dt))
    if ns>400000: return rho,ns,np.nan,0
    dt=T/ns; u=exact(x,0); f=lambda u:-6*u*(M1@u)-M3@u; t=time.time()
    with np.errstate(all='ignore'):
        for i in range(ns):
            a=f(u); b=f(u+dt/2*a); c=f(u+dt/2*b); d=f(u+dt*c); u=u+dt/6*(a+2*b+2*c+d)
    return rho,ns,(abs(u-exact(x,T)).max() if np.isfinite(u).all() else np.inf),time.time()-t
for N in (128,160,192,256):
    for al in (0,0.99,0.999,0.9999):
        r=explicit(N,al)
        print('N %d alpha %.4f  Lawson dt .005 %.1e  .0025 %.1e  .00125 %.1e | explicit: rho %.1e steps %d err %.1e (%.1fs)'%(N,al,lawson(N,al,0.005),lawson(N,al,0.0025),lawson(N,al,0.00125),r[0],r[1],r[2],r[3]))
