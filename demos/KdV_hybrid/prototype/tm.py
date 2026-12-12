import numpy as np, sys, time, scipy.sparse.linalg as spl, scipy.linalg as sl
import proto
proto.L=float(sys.argv[2]); from proto import *; from fd import fdmat
N=int(sys.argv[1]); L=proto.L
xi,w,s,M1,M3=cheb(N); x=L*xi; n=N-1; I=np.eye(n)
F3=fdmat(N,L,3,2,1); F1=fdmat(N,L,1,1,1)
h=0.02; u=exact(x,2.3); ux=M1@u; b=-6*u*ux-M3@u
t=time.time()
for r in range(3):
    A=I/(0.231*h)+(M3+6*u[:,None]*M1+np.diag(6*ux)); lu=sl.lu_factor(A)
    for k in range(4): xd=sl.lu_solve(lu,b)
td=(time.time()-t)/3
# banded preconditioner: bands 2 below.. 2 above cover both stencils
Pm=I/(0.231*h)+(F3+6*u[:,None]*F1+np.diag(6*F1@u))
ab=np.zeros((5,n))
for d in range(-2,3): ab[2-d,max(d,0):n+min(d,0)]=np.diag(Pm,d)
mv=lambda v:v/(0.231*h)+M3@v+6*u*(M1@v)+6*ux*v
cnt=[0]
def op(v): cnt[0]+=1; return mv(v)
for tol in (1e-4,1e-8):
    cnt[0]=0; t=time.time()
    for k in range(4):
        xs,info=spl.gmres(spl.LinearOperator((n,n),op),b,M=spl.LinearOperator((n,n),lambda v:sl.solve_banded((2,2),ab,v)),tol=tol,restart=150)
    tg=time.time()-t
    print('N %d: dense LU + 4 solves %.1f ms;  4 GMRES solves to %.0e: %.1f ms, %d matrix-vector products, error vs dense %.1e'%(N,td*1e3,tol,tg*1e3,cnt[0],abs(xs-xd).max()/abs(xd).max()))
