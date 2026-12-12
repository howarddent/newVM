import numpy as np, time, scipy.linalg as sl
from scipy.integrate import solve_ivp
from bops import *
sw=SW('sw4.txt'); T=30.0; x0=-60.0
def explicit(x,Ms,bc=None):
    rho=abs(np.linalg.eigvals(lin(Ms,Re))).max(); dt=0.8*2.78/rho; ns=int(np.ceil(T/dt)); dt=T/ns
    if ns>300000: return ns,np.nan,0
    v=sw.at(x,x0); f=lambda v:rhs(v,Ms,Re); t=time.time()
    with np.errstate(all='ignore'):
        for i in range(ns):
            a=f(v); b=f(v+dt/2*a); c=f(v+dt/2*b); d=f(v+dt*c); v=v+dt/6*(a+2*b+2*c+d)
            if bc: v=bc(v)
    e=abs(v-sw.at(x,x0+sw.c*T)).max() if np.isfinite(v).all() else np.inf
    return ns,e,time.time()-t
def radau(x,Ms):
    v=sw.at(x,x0); t=time.time()
    r=solve_ivp(lambda t,v:rhs(v,Ms,Re),(0,T),v,method='Radau',jac=lambda t,v:jac(v,Ms,Re),rtol=1e-9,atol=1e-11)
    return r.t.size,abs(r.y[:,-1]-sw.at(x,x0+sw.c*T)).max(),time.time()-t
def lawson(x,Ms,dt,bc=None):
    Lm=lin(Ms,Re); ns=int(round(T/dt)); dt=T/ns; E=sl.expm(dt/2*Lm); v=sw.at(x,x0)
    f=lambda v:rhs(v,Ms,Re)-Lm@v
    with np.errstate(all='ignore'):
        for i in range(ns):
            a=f(v); Ev=E@v; b=f(E@(v+dt/2*a)); c=f(Ev+dt/2*b); d=f(E@(Ev+dt*c))
            v=E@(Ev+dt/6*(E@a)+dt/3*(b+c))+dt/6*d
            if bc: v=bc(v)
    return abs(v-sw.at(x,x0+sw.c*T)).max() if np.isfinite(v).all() else np.inf
cases=[('cheb 128',cheb_ops(128,0),None),('cheb 192',cheb_ops(192,0),None),('KTE .99 192',cheb_ops(192,0.99),None),('KTE .99 256',cheb_ops(256,0.99),None),('KTE .999 256',cheb_ops(256,0.999),None),('KTE .999 384',cheb_ops(384,0.999),None)]
for N in (257,385,513):
    x,Ms,bc=fc_ops(N); cases.append(('FC %d'%N,(x,Ms,None),bc))
for name,(x,Ms,_),bc in cases:
    ns,ee,te=explicit(x,Ms,bc); nr,er,tr=radau(x,Ms)
    print('%-13s explicit %7d steps err %.1e (%.1fs) | Radau %4d steps err %.1e (%.1fs) | Lawson dt .1 %.1e  .05 %.1e  .025 %.1e'%(name,ns,ee,te,nr,er,tr,lawson(x,Ms,0.1,bc),lawson(x,Ms,0.05,bc),lawson(x,Ms,0.025,bc)))
