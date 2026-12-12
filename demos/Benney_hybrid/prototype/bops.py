import numpy as np
from fc import deriv
Re=4.0; We=250.0; eps=0.04; B=1/np.tan(np.pi/10); Ax=100.0
def coefs(Re): return 0.4*Re, B/3, We*eps*eps/3
def cheb_ops(N,al,Ax=Ax):
    n=N-1; j=np.arange(1,N); xi=np.cos(np.pi*j/N); w=(-1.0)**j*np.sin(np.pi*j/N)**2
    s=(1-xi*xi)**2; s1=-4*xi*(1-xi*xi); s2=12*xi*xi-4; s3=24*xi; s4=24.0
    Dq=np.zeros((n,n))
    for i in range(n):
        d=xi[i]-xi; d[i]=1; Dq[i]=(w/w[i])/d; Dq[i,i]=0; Dq[i,i]=-Dq[i].sum()
    D2=Dq@Dq; D3=D2@Dq; D4=D2@D2; I=np.eye(n); c=lambda v:v[:,None]
    A1=(np.diag(s1)+c(s)*Dq)/s[None,:]
    A2=(np.diag(s2)+2*c(s1)*Dq+c(s)*D2)/s[None,:]
    A3=(np.diag(s3)+3*c(s2)*Dq+3*c(s1)*D2+c(s)*D3)/s[None,:]
    A4=(s4*I+4*c(s3)*Dq+6*c(s2)*D2+4*c(s1)*D3+c(s)*D4)/s[None,:]
    if al==0:
        return Ax*xi,[A1/Ax,A2/Ax**2,A3/Ax**3,A4/Ax**4],(xi,w,s,al)
    k=np.arcsin(al)/(Ax*al); r=1-al*al*xi*xi
    p=k*np.sqrt(r); p1=-k*al*al*xi/np.sqrt(r); p2=-k*al*al/r**1.5; p3=-3*k*al**4*xi/r**2.5
    M1=c(p)*A1
    M2=c(p*p)*A2+c(p*p1)*A1
    M3=c(p**3)*A3+c(3*p*p*p1)*A2+c(p*p1*p1+p*p*p2)*A1
    M4=c(p**4)*A4+c(6*p**3*p1)*A3+c(7*p*p*p1*p1+4*p**3*p2)*A2+c(p*p1**3+4*p*p*p1*p2+p**3*p3)*A1
    return Ax*np.arcsin(al*xi)/np.arcsin(al),[M1,M2,M3,M4],(xi,w,s,al)
def fc_ops(N,Ax=Ax):
    x=np.linspace(-Ax,Ax,N); h=x[1]-x[0]; I=np.eye(N); Ms=[np.zeros((N,N)) for k in range(4)]
    def bc(v):
        v=v.copy(); v[0]=v[-1]=0; v[1]=v[2]/4; v[-2]=v[-3]/4; return v
    for j in range(N):
        d=deriv(bc(I[j]),h,(1,2,3,4))
        for k in range(4):
            d[k][[0,1,-2,-1]]=0; Ms[k][:,j]=d[k]
    return x,Ms,bc
def rhs(v,Ms,Re):
    a,b,c=coefs(Re); h=1+v; h1,h2,h3,h4=[M@v for M in Ms]
    return -h*h*h1-eps*((6*a*h**5-3*b*h*h)*h1*h1+(a*h**6-b*h**3)*h2+3*c*h*h*h1*h3+c*h**3*h4)
def jac(v,Ms,Re):
    a,b,c=coefs(Re); h=1+v; h1,h2,h3,h4=[M@v for M in Ms]; d=lambda z:z[:,None]
    J=-(np.diag(2*h*h1)+d(h*h)*Ms[0])
    J-=eps*(np.diag((30*a*h**4-6*b*h)*h1*h1+(6*a*h**5-3*b*h*h)*h2+6*c*h*h1*h3+3*c*h*h*h4)
            +d(2*(6*a*h**5-3*b*h*h)*h1+3*c*h*h*h3)*Ms[0]+d(a*h**6-b*h**3)*Ms[1]+d(3*c*h*h*h1)*Ms[2]+d(c*h**3)*Ms[3])
    return J
def lin(Ms,Re):
    a,b,c=coefs(Re); return -Ms[0]-eps*((a-b)*Ms[1]+c*Ms[3])
class SW:
    def __init__(s,fn):
        d=np.loadtxt(fn); s.c=d[0]; H=d[1:]-1; s.N=len(H); s.F=np.fft.rfft(H)/s.N; s.k=2*np.pi*np.arange(len(s.F))/(2*Ax)
    def at(s,x,x0):   # v = H(x - x0) - 1 ; H given on -Ax + i 2Ax/N
        ph=np.exp(1j*np.outer(x-x0+Ax,s.k)); F=s.F.copy(); F[1:]*=2
        if s.N%2==0: F[-1]/=2
        return (ph@F).real
if __name__=='__main__':
    sw=SW('sw4.txt'); print('wave tail at +-100: %.1e, +-60: %.1e'%(abs(sw.at(np.array([100.0]),0))[0],abs(sw.at(np.array([60.0]),0))[0]))
    for name,(x,Ms,_) in (('cheb 128',cheb_ops(128,0)),('cheb 256',cheb_ops(256,0)),('KTE .99 256',cheb_ops(256,0.99)),('KTE .999 256',cheb_ops(256,0.999)),('KTE .9999 256',cheb_ops(256,0.9999)),('KTE .9999 384',cheb_ops(384,0.9999)),('FC 257',fc_ops(257)),('FC 385',fc_ops(385)),('FC 513',fc_ops(513))):
        ev=np.linalg.eigvals(lin(Ms,Re)); v=sw.at(x,-60.0)
        # consistency: rhs of the travelling wave should be -c v_x
        r=rhs(v,Ms,Re)+sw.c*(Ms[0]@v)
        print('%-14s n %d  rho %.2e  max Re(eig) %.3f   wave residual %.1e'%(name,len(x),abs(ev).max(),ev.real.max(),abs(r).max()))
