"""Numerical p=2 check using rescaled terminal intervals near the dip."""
from experiment import a,A,logH,rule,W
import numpy as np
from scipy.special import logsumexp
from scipy.optimize import brentq

def estimate(j,w):
    y,p=rule(j)
    mask=(y>=.25)&(y<.5)
    y,p=y[mask],p[mask]
    v=W(2*w*np.exp(-2*A))/2
    scale=v/(2*w)
    # Extra terminal intervals beyond the saddle on each side
    # are retained as a check against overly narrow window selection.
    k=max(1,int((A+v)/a)-2)
    X=[]
    L=[]
    logwt=np.log(p)
    t=y.copy()
    for r in range(1,k+8):
        t=t/2
        logwt=logwt+2*np.log(np.sin(np.pi*t))
        if r>=k-5:
            X.append(t)
            L.append(logwt)
    y=np.concatenate(X)
    logwt=np.concatenate(L)
    c=a-A
    D=-.5*np.log1p(-y*y)
    q=np.arctanh(y)
    S=(1+y)/2
    T=(1-y)/2
    # Stable expression for log(H(S)/H(T)) for very small y.
    # sqrt(w) can exceed 10^12. Below 1e-6 use the linear Taylor term.
    Hprime=sum(np.pi*2.**(-i)/np.tan(np.pi*.5/2**i)-2 for i in range(1,30))
    Hrat=np.where(y<1e-6,Hprime*y,logH(S)-logH(T))
    mid=(logH(S)+logH(T))+((c+D)**2+q*q)/a
    common=logwt+mid+2*np.log(np.cos(np.pi*y/2))
    def mean(h):
        # half the log ratio of right and left squared weights
        tilt=Hrat-2*(c+D)*q/a+2*w*q*(D-h)/a
        score=common-w*((D-h)**2+q*q)/a+np.logaddexp(tilt,-tilt)
        return np.dot((D-h)-q*np.tanh(tilt),np.exp(score-logsumexp(score)))
    assert mean(-scale)<0<mean(3*scale)
    rel=brentq(lambda x:mean(x*scale),-1,3,xtol=1.e-12)
    return rel*scale,scale,rel
if __name__=='__main__':
    print("log2_w,depth,local_minimum_shift,asymptotic_scale,ratio")
    for b in [12,16,20,24,28,32,48,64,96,128,256,512]:
        for j in (12,15):
            print(b,j,*estimate(j,float(2**b)),sep=',')
