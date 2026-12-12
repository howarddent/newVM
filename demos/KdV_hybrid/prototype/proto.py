import numpy as np, scipy.linalg as sl, time, sys
A1,A2,X1,X2,L,T=2.0,0.5,-12.0,-5.0,20.0,5.5
k1,k2=np.sqrt(2*A1),np.sqrt(2*A2); logA=2*np.log(abs(k1-k2)/(k1+k2))
xf1,xf2=X1,X2+logA/k2
def exact(x,t):
    x=np.asarray(x,float)
    a1=k1*(x-xf1)-k1**3*t; a2=k2*(x-xf2)-k2**3*t
    # u = 2 (ln F)_xx
    m=np.maximum(0,np.maximum(a1,np.maximum(a2,a1+a2+logA)))
    e1,e2,e12=np.exp(a1-m),np.exp(a2-m),np.exp(a1+a2+logA-m); e0=np.exp(-m)
    F=e0+e1+e2+e12; F1=k1*e1+k2*e2+(k1+k2)*e12; F2=k1*k1*e1+k2*k2*e2+(k1+k2)**2*e12
    return 2*(F2*F-F1*F1)/F**2
def cheb(N):
    n=N-1; j=np.arange(1,N); xi=np.cos(np.pi*j/N); w=(-1.0)**j*np.sin(np.pi*j/N)**2
    s=(1-xi)**2*(1+xi); s1=(1-xi)*(-1-3*xi); s2=6*xi-2
    Dq=np.zeros((n,n))
    for i in range(n):
        d=xi[i]-xi; d[i]=1; Dq[i]=(w/w[i])/d; Dq[i,i]=0; Dq[i,i]=-Dq[i].sum()
    Dq2=Dq@Dq; Dq3=Dq2@Dq
    M1=(np.diag(s1)+s[:,None]*Dq)/s[None,:]/L
    M3=(6*np.eye(n)+3*s2[:,None]*Dq+3*s1[:,None]*Dq2+s[:,None]*Dq3)/s[None,:]/L**3
    return xi,w,s,M1,M3
def interp(xi,w,s,xe):   # cheb interior values -> values at xe (in -1..1)
    P=np.zeros((len(xe),len(xi)))
    for r,x in enumerate(xe):
        d=x-xi
        if np.any(d==0): P[r,np.argmin(abs(d))]=1; continue
        c=w/d; P[r]=c/c.sum()*((1-x)**2*(1+x))/s
    return P
def trig_eval(M,xe):     # uniform periodic samples (M pts on [-L,L)) -> values at xe
    xu=-L+2*L*np.arange(M)/M; kk=np.fft.fftfreq(M,1.0/M)
    if M%2==0: kk[M//2]=0
    B=np.exp(1j*np.pi/L*np.outer(xe+L,kk))            # (ne,M) modes
    F=np.exp(-1j*np.pi/L*np.outer(kk,xu+L))/M         # modes from samples
    R=(B@F).real
    if M%2==0: R+=np.outer(np.cos(np.pi/L*(M//2)*(xe+L)),np.cos(np.pi*np.arange(M)))/M
    return R
def err(u,x,t): return abs(u-exact(x,t)).max()
if __name__=='__main__':
    N=int(sys.argv[1]) if len(sys.argv)>1 else 128
    xi,w,s,M1,M3=cheb(N); x=L*xi; u0=exact(x,0)
    ev3=np.linalg.eigvals(M3); print('N',N,'rho(M3) %.3g  max Re %.3g'%(abs(ev3).max(),ev3.real.max()*-1))
    print(' explicit RK4 on the Chebyshev grid: dt <= %.3g, %d steps to t=%.1f'%(2.78/abs(ev3).max(),T*abs(ev3).max()/2.78,T))
    e1=np.linalg.eigvals(6*u0[:,None]*M1+np.diag(6*M1@u0)); print(' nonlinear part alone on the Chebyshev grid: rho %.3g -> RK4 dt <= %.3g'%(abs(e1).max(),2.78/abs(e1).max()))
    print(' min spacing: cheb %.4g, at the solitons ~%.3g'%(L*(1-np.cos(np.pi/N)),L*np.pi/N))
