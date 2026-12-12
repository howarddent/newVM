import numpy as np, scipy.linalg as sl, time
from proto import *
from fc import deriv
def bc(u):
    u=u.copy(); u[0]=u[-1]=0; u[-2]=u[-3]/4; return u
def run(N,dt):
    x=np.linspace(-L,L,N); h=x[1]-x[0]; I=np.eye(N); M=np.zeros((N,N))
    for j in range(N):
        r=deriv(bc(I[j]),h,(3,))[0]; r[0]=r[-1]=r[-2]=0; M[:,j]=r
    ns=int(round(T/dt)); dt=T/ns; E=sl.expm(-dt/2*M)
    def f(u):
        u=bc(u); r=-6*u*deriv(u,h,(1,))[0]; r[0]=r[-1]=r[-2]=0; return r
    u=exact(x,0); t=time.time()
    with np.errstate(all='ignore'):
        for i in range(ns):
            a=f(u); Eu=E@u; b=f(E@(u+dt/2*a)); c=f(Eu+dt/2*b); d=f(E@(Eu+dt*c))
            u=bc(E@(Eu+dt/6*(E@a)+dt/3*(b+c))+dt/6*d)
            if not np.isfinite(u).all(): break
    return abs(u-exact(x,T)).max() if np.isfinite(u).all() else np.inf, ns, time.time()-t, abs(np.linalg.eigvals(M)).max()
for N in (129,193,257,385):
    for dt in (0.01,0.005,0.0025,0.00125):
        e,ns,tt,rho=run(N,dt); print('N %d dt %.5f steps %d err %.2e  %.2f s  (rho %.2g)'%(N,dt,ns,e,tt,rho))
