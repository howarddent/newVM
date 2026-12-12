import numpy as np, sys, scipy.sparse.linalg as spl, scipy.linalg as sl
import proto
proto.L=float(sys.argv[2]); from proto import *; from fd import fdmat
N=int(sys.argv[1]); L=proto.L
xi,w,s,M1,M3=cheb(N); x=L*xi; u0=exact(x,0); n=N-1; I=np.eye(n)
F3=fdmat(N,L,3,2,1); F1=fdmat(N,L,1,1,1)
f=lambda u:-6*u*(M1@u)-M3@u
g=1+1/np.sqrt(2)
def ros2w(dt,scale=1.0,full=False):
    ns=int(round(T/dt)); dt=T/ns; u=u0.copy()
    for i in range(ns):
        if full: A=-(M3+6*u[:,None]*M1+np.diag(6*M1@u))
        else: A=-(scale*F3+6*u[:,None]*F1+np.diag(6*F1@u))
        W=I-g*dt*A
        k1=np.linalg.solve(W,f(u)); k2=np.linalg.solve(W,f(u+dt*k1)-2*k1)
        u=u+1.5*dt*k1+0.5*dt*k2
        if not np.isfinite(u).all() or abs(u).max()>1e3: return np.inf
    return err(u,x,T)
for dt in ():
    print('dt %.4f  ROS2 exact Jacobian %.2e   W: FD x1 %.2e  x1.5 %.2e  x2 %.2e  x4 %.2e'%(dt,ros2w(dt,full=True),ros2w(dt,1),ros2w(dt,1.5),ros2w(dt,2),ros2w(dt,4)))
# GMRES counts for the Kaps-Rentrop matrix at a typical step
for h in (0.005,0.02,0.05):
    u=exact(x,2.3); A=I/(0.231*h)+(M3+6*u[:,None]*M1+np.diag(6*M1@u)); Pm=I/(0.231*h)+(F3+6*u[:,None]*F1+np.diag(6*F1@u))
    lu=sl.lu_factor(Pm); cnt=[0]
    def cb(r): cnt[0]+=1
    b=f(u)
    for tol in (1e-6,1e-10):
        cnt[0]=0
        xs,info=spl.gmres(A,b,M=spl.LinearOperator((n,n),lambda v:sl.lu_solve(lu,v)),tol=tol,restart=80,callback=cb,callback_type='pr_norm')
        print('  h %.3f GMRES to %.0e: %d iterations, true rel resid %.1e'%(h,tol,cnt[0],np.linalg.norm(A@xs-b)/np.linalg.norm(b)))
