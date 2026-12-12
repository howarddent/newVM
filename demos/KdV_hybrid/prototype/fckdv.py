import numpy as np, sys, time
from proto import *
from fc import deriv, C
def run(N,cfl=0.8,bc=True):
    x=np.linspace(-L,L,N); h=x[1]-x[0]; kmax=np.pi/h
    dt=cfl*2.8/kmax**3; ns=int(np.ceil(T/dt)); dt=T/ns
    def f(u):
        u=u.copy(); u[0]=u[-1]=0; u[-2]=u[-3]/4
        d1,d3=deriv(u,h,(1,3)); r=-6*u*d1-d3
        r[0]=r[-1]=r[-2]=0
        return r
    u=exact(x,0); t=time.time()
    with np.errstate(all='ignore'):
        for i in range(ns):
            a=f(u); b=f(u+dt/2*a); c=f(u+dt/2*b); dd=f(u+dt*c); u=u+dt/6*(a+2*b+2*c+dd); u[-2]=u[-3]/4
            if not np.isfinite(u).all(): return N,dt,ns,np.inf,time.time()-t
    return N,dt,ns,abs(u-exact(x,T)).max(),time.time()-t
for N in (129,193,257,385,513):
    for cfl in (0.9,0.45):
        print('N %d  dt %.2e  steps %d  err %.2e  %.1f s'%run(N,cfl))
