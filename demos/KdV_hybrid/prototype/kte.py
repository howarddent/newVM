import numpy as np, scipy.linalg as sl, sys, time
from proto import exact, T
L=20.0
def build(N,al):
    n=N-1; j=np.arange(1,N); xi=np.cos(np.pi*j/N); w=(-1.0)**j*np.sin(np.pi*j/N)**2
    s=(1-xi)**2*(1+xi); s1=(1-xi)*(-1-3*xi); s2=6*xi-2
    Dq=np.zeros((n,n))
    for i in range(n):
        d=xi[i]-xi; d[i]=1; Dq[i]=(w/w[i])/d; Dq[i,i]=0; Dq[i,i]=-Dq[i].sum()
    Dq2=Dq@Dq; Dq3=Dq2@Dq; I=np.eye(n)
    A1=(np.diag(s1)+s[:,None]*Dq)/s[None,:]
    A2=(np.diag(s2)+2*s1[:,None]*Dq+s[:,None]*Dq2)/s[None,:]
    A3=(6*I+3*s2[:,None]*Dq+3*s1[:,None]*Dq2+s[:,None]*Dq3)/s[None,:]
    if al==0: return L*xi,A1/L,A3/L**3
    a=np.arcsin(al); r=1-al*al*xi*xi
    g1=L*al/(a*np.sqrt(r)); g2=L*al**3*xi/(a*r**1.5); g3=L*al**3*(1+2*al*al*xi*xi)/(a*r**2.5)
    x=L*np.arcsin(al*xi)/a
    M1=A1/g1[:,None]
    M3=A3/g1[:,None]**3-(3*g2/g1**4)[:,None]*A2+(3*g2**2/g1**5-g3/g1**4)[:,None]*A1
    return x,M1,M3
if __name__=='__main__':
    for N in (128,192,256):
        for al in (0,0.9,0.99,0.999,1/np.cosh(abs(np.log(1e-8))/N),1/np.cosh(abs(np.log(1e-12))/N)):
            x,M1,M3=build(N,al); ev=np.linalg.eigvals(M3)
            # space error: differentiate the exact solution
            u=exact(x,2.3); h=1e-4
            d3=(exact(x+2*h,2.3)-2*exact(x+h,2.3)+2*exact(x-h,2.3)-exact(x-2*h,2.3))/(2*h**3)
            print('N %d alpha %.5f  rho(M3) %.2e  min Re %.2e  min spacing %.4f (even %.4f)  u_xxx err %.1e'%(N,al,abs(ev).max(),ev.real.min(),abs(np.diff(x)).min(),2*L/N,abs(M3@u-d3).max()))
