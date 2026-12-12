import numpy as np
from fc import deriv
L=20.0
def spec(N,mode,filt=None):
    x=np.linspace(-L,L,N); h=x[1]-x[0]; I=np.eye(N); M=np.zeros((N,N))
    for j in range(N):
        e=I[j].copy()
        if mode>=1: e[0]=e[-1]=0
        if mode==2: e[-2]=e[-3]/4          # u_x(L)=0 with u(L)=0: 3-point one-sided -> u[-2] = u[-3]/4
        if mode==3: e[1]=e[2]/4            # the condition at the other end instead
        r=-deriv(e,h,(3,))[0]
        if mode>=1: r[0]=r[-1]=0
        if mode==2: r[-2]=0
        if mode==3: r[1]=0
        M[:,j]=r
    ev=np.linalg.eigvals(M); return ev.real.max(),abs(ev).max()
for N in (65,129,257):
    print(N,' '.join('mode %d: max Re %.2e (|max| %.1e)'%((m,)+spec(N,m)) for m in (0,1,2,3)))
