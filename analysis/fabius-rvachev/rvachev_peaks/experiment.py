"""Numerical checks and figure coordinates. Python 3 + NumPy + SciPy.
All entries in this script are non-rigorous checks. See certify.py separately.
"""
from math import pi,log,sqrt,exp,factorial
import numpy as np
from scipy.special import lambertw, logsumexp
from scipy.optimize import minimize_scalar
from scipy.integrate import quad

a=log(2)
lam=sqrt(.75)
A=log(pi)-a/2                    # p=2
W=lambda x: float(lambertw(x).real)
sinc=np.sinc
def logH(x):
    x=np.asarray(x)
    return sum(np.log(np.abs(sinc(x/2**i))) for i in range(1,31))

def logB(x,n):
    y=x
    ans=0.
    for _ in range(n):
        y=(1-y)/2
        ans+=np.log(np.sin(pi*y)/lam)
    return ans

def Bs(n):
    res=minimize_scalar(lambda x:-logB(x,n),bounds=(0,.5),method='bounded',options={'xatol':1.e-14})
    return res.x,exp(-res.fun)

def lobe(k,offset=0):
    # interval [2^k + offset, 2^k + offset + 1], logs up to an additive constant
    def L(t):
        if t<=0 or t>=1: return -np.inf
        v=offset+t
        # Cancel the small-argument factors analytically.
        z=v*2.**(-k)
        return (k+1)*(log(v)-np.log1p(z))+float(logH(1+z)-logH(z)+logH(v))+log(np.sin(pi*t)/(pi*v))
    r=minimize_scalar(lambda t:-L(t),bounds=(0,1),method='bounded',options={'xatol':1.e-14})
    area=quad(lambda t:exp(L(t)+r.fun),0,1,points=[r.x],epsabs=1.e-13)[0]
    return k*(1-r.x),1/(area*k)

def rule(j):
    # Quadrature for the conformal probability via the terminal value 1/2.
    y=np.array([.5])
    weights=np.ones(1)
    for _ in range(j):
        p=np.sin(pi*y/2)**2
        weights=np.r_[weights*p,weights*(1-p)]
        y=np.r_[y/2,(y+1)/2]
    assert abs(sum(weights[:16])+np.sum(weights[16:])-1)<2.e-13
    return y,weights

def chart(j):
    s,weights=rule(j)
    use=(s>=.25)&(s<.5)
    s=s[use]
    t=-np.log(s)-A
    return t,np.log(weights[use])+2*logH(s)+t*t/a

def G(w,c,chartdata):
    t,logmass=chartdata
    near=round((c-float(t.mean()))/a)
    # Periodize the Gaussian. Terms outside the displayed range are negligible.
    K=sum(np.exp(-w/a*(t+i*a-c)**2) for i in range(near-9,near+10))
    return sqrt(float(np.dot(K,np.exp(logmass))))

def Ginf(w,c,j):
    # Restriction to all preimages of the two-cycle of depth at most j.
    s=np.array([1/3,2/3])
    lw=np.zeros(2)
    for _ in range(j):
        s=np.r_[s/2,(s+1)/2]
        lw=np.r_[lw,lw]+np.log(np.sin(pi*s)/lam)
    use=(s>=.25)&(s<.5)
    t=-np.log(s[use])-A+log(lam)
    lb=logH(s[use])+t*t/(2*a)+lw[use]+log(Bs(48)[1])
    d=(t-c+a/2)%a-a/2
    return exp(float(np.max(lb-w*d*d/(2*a))))

def check_annulus(n,j):
    # Use N_2 of the original uncompleted weight. No Lambert change in the integrand.
    x,wt=rule(j)
    u=np.log(wt)+2*logH(1+x)-2*n*np.log1p(x)
    F=logsumexp(u)/2
    w=W(a*n*exp(-A))
    est=float(logH(1.))-(w*w+2*w)/(2*a)+log(G(w,w,chart(j)))
    return F,est,exp(F-est)

def secondary(w,chartdata):
    c=a-A
    v=W(2*w*exp(-2*A))/2
    K=sqrt(2)*exp(float(logH(.5))+c*c/(2*a))
    return G(w,c,chartdata)/(K*exp(-(v*v+v)/(2*a))*G(2*v,v,chartdata))

def phase_plot():
    # Drawn in the paper by TikZ. Plot abscissa is displacement from the dyadic phase.
    t,lm=chart(16)
    data=[]
    for v in np.linspace(-.5,.5,301):
        row=[v]
        for w in [512,8192]:
            d=(t-(a-A)-a*v+a/2)%a-a/2
            row.append(.5*logsumexp(lm-w*d*d/a))
        data.append(row)
    np.savetxt('phase.csv',data,delimiter=',',header='phase_over_log2,logG512,logG8192',comments='',fmt='%.10f')
    for i in [1,2]:
        print('logG range',min(y[i] for y in data),max(y[i] for y in data))

def main():
    print('max B_j: depth, location, value')
    for j in [2,4,8,16,32,48]:
        print(j,*Bs(j))
    print('k, k(1-t), M/(area*k) for first lobe, for next lobe')
    for k in [8,16,32,64,128,256,512]:
        print(k,*lobe(k),*lobe(k,1))
    print('n,j,log N2, log Gaussian prediction,ratio')
    for n in [32,128,512,2048]:
        for j in [17,19]:
            print(n,j,*check_annulus(n,j))
    print('w, numerical secondary ratio at p=2 using j=16 and j=19')
    r1,r2=chart(16),chart(19)
    for w in [256,4096,65536,1048576,16777216]:
        print(w,secondary(w,r1),secondary(w,r2))
    print('w, Ginf at dyadic phase, depths 12,16,19')
    for w in [256,4096,65536]:
        print(w,*(Ginf(w,a-A+log(lam),j) for j in [12,16,19]))
    print('first 6 Fourier coefficients of nu2')
    x,p=rule(18)
    print([np.dot(p,np.cos(2*pi*n*x)) for n in range(6)])
    s2=pi*pi/4
    print('critical t',1.5*(sqrt(2*a)*s2)**(2/3))
    phase_plot()

if __name__=='__main__': main()
