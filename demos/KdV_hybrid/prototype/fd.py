import numpy as np, sys, scipy.linalg as sl, scipy.sparse.linalg as spl
import proto
from proto import *
def weights(xs, x0, m, dcond=None):
    # weights w with sum w_k u(xs_k) (+ c u'(dcond)) = u^(m)(x0), exact for polynomials
    n=len(xs)+(dcond is not None); h=np.ptp(xs)
    A=np.zeros((n,n)); b=np.zeros(n)
    for p in range(n):
        A[p,:len(xs)]=((xs-x0)/h)**p
        if dcond is not None: A[p,-1]=p*((dcond-x0)/h)**(p-1)/h if p>0 else 0
        if p==m: b[p]=np.prod(np.arange(1,m+1))/h**m
    return np.linalg.solve(A,b)[:len(xs)]
def fdmat(N,L,m,lo,hi):
    # derivative m at interior Chebyshev nodes from nodes i-lo..i+hi (full node index 0..N, x_0=+L)
    xa=L*np.cos(np.pi*np.arange(N+1)/N); M=np.zeros((N-1,N-1))
    for i in range(1,N):
        a=i-lo; b=i+hi
        if a<0: b-=a; a=0
        if b>N: a-=b-N; b=N
        idx=np.arange(a,b+1)
        w=weights(xa[idx],xa[i],m, xa[0] if (a==0 and m==3) else None)
        for k,j in enumerate(idx):
            if 1<=j<=N-1: M[i-1,j-1]=w[k]
    return M
if __name__=='__main__':
    N=int(sys.argv[1]); xi,w,s,M1,M3=cheb(N); c=0.231*0.02
    I=np.eye(N-1)
    for lo,hi in ((2,2),(1,2),(2,1),(3,2),(2,3),(3,3)):
        F=fdmat(N,L,3,lo,hi)
        ef=np.linalg.eigvals(F); 
        P=np.linalg.solve(I+c*F,I+c*M3); e=np.linalg.eigvals(P)
        print('stencil -%d..+%d: max Re eig(FD) %.2e (must be >=0-ish: min %.2e)  precond eigs |.| %.3f..%.3f  |e-1|max %.3f'%(lo,hi,ef.real.max(),ef.real.min(),abs(e).min(),abs(e).max(),abs(e-1).max()))
