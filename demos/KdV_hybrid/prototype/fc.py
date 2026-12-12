import numpy as np
D=np.load('fc_d5_c27.npz'); A=D['A']; Q=D['Q']; d=Q.shape[0]; C=A.shape[0]
def cont(f):
    # f on N equispaced points -> periodic extension on N+C points
    r=A@(Q.T@f[-d:])                 # right end blended to zero, going right
    l=A@(Q.T@f[:d][::-1])            # left end, going left (reflected)
    return np.concatenate([f,r+l[::-1]])
def deriv(f,h,orders):
    N=len(f); fe=cont(f); M=N+C; k=2*np.pi*np.fft.rfftfreq(M,h); F=np.fft.rfft(fe)
    if M%2==0: pass
    return [np.fft.irfft((1j*k)**m*F,M)[:N] for m in orders]
if __name__=='__main__':
    for N in (33,65,129,257,513):
        x=np.linspace(0,1,N); h=x[1]-x[0]; f=np.exp(x)*np.sin(5*x)
        d1,d3=deriv(f,h,(1,3))
        e1=np.exp(x)*(np.sin(5*x)+5*np.cos(5*x)); e3=np.exp(x)*(-74*np.sin(5*x)-110*np.cos(5*x))
        print(N,'f\' err %.1e   f\'\'\' err %.1e   max continuation %.2g'%(abs(d1-e1).max(),abs(d3-e3).max(),abs(cont(f)).max()))
