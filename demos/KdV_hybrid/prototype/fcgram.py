# FC(Gram) continuation matrices (Bruno & Lyon 2010; Amlani & Bruno 2016), in high precision
import mpmath as mp, numpy as np, sys, time
def build(d=5,C=27,Z=12,E=25,over=20,digits=80):
    mp.mp.dps=digits
    P=d+C+Z+E                      # period, in grid steps
    g=P//2                         # modes -g..g
    # fine points on the match interval [0,d-1] and the zero interval [d+C, d+C+Z-1]
    tm=[mp.mpf(i)/over for i in range((d-1)*over+1)]
    tz=[d+C+mp.mpf(i)/over for i in range((Z-1)*over+1)]
    ts=tm+tz
    cols=[lambda t:mp.mpf(1)]
    def basis(t):
        r=[mp.mpf(1)]
        for k in range(1,g+1):
            a=2*mp.pi*k*t/P; r+= [mp.cos(a),mp.sin(a)]
        return r
    Bm=mp.matrix([basis(t) for t in ts])
    # Gram polynomials: orthonormal on the d grid points 0..d-1
    V=mp.matrix(d,d)
    for i in range(d):
        for j in range(d): V[i,j]=mp.mpf(i)**j
    Q,R=mp.qr(V)                   # columns of Q: the polynomials at the d points
    Rinv=R**-1
    A=mp.matrix(C,d)
    U,S,Vh=mp.svd_r(Bm,full_matrices=False)
    tol=mp.mpf(10)**(-digits//2)
    for k in range(d):
        # polynomial k on the fine match points: monomials times Rinv column k
        rhs=mp.matrix(len(ts),1)
        for r,t in enumerate(tm):
            rhs[r]=sum(t**j*Rinv[j,k] for j in range(d))
        c=U.T*rhs
        for i in range(len(S)): c[i]=c[i]/S[i] if S[i]>tol*S[0] else 0
        co=Vh.T*c
        for m in range(C):
            b=basis(mp.mpf(d+m)); A[m,k]=sum(b[i]*co[i] for i in range(len(b)))
    return np.array(A.tolist(),float),np.array(Q.tolist(),float)
if __name__=='__main__':
    t=time.time(); A,Q=build(); print('built in %.0f s'%(time.time()-t)); np.savez('fc_d5_c27.npz',A=A,Q=Q); print(abs(A).max())
