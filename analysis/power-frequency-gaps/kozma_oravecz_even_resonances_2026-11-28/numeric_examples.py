"""Optional high-precision illustrations, not used in the proof (requires mpmath)."""
from math import comb, factorial
import mpmath as mp

def cheb(n):
    v,w=[1],[0,1]
    for j in range(2,n+1):
        t=[0]+[2*c for c in w]
        for k,a in enumerate(v): t[k]-=a
        v,w=w,t
    return w

def gap(m, k, eps):
    n=2*k+1
    d=(mp.pi*comb(2*k,k)*factorial(n)/(4*m*mp.fprod(1+m*j for j in range(n))))**(mp.mpf(1)/n)
    c=d**n/2**(n-1)
    T=cheb(n)
    p=[c*T[2*i+1]/d**(2*i+1) for i in range(k)]
    nodes=[d*mp.cos((2*i+1)*mp.pi/n) for i in range(k)]+[-d]
    delta=eps**n
    f=[2*m*j+1+j*delta for j in range(k+1)]
    ph=[j*mp.pi*delta/2 for j in range(k+1)]
    inv=mp.inverse(mp.matrix([[(mp.mpf((-1)**i)/factorial(2*i+1))*w**(2*i+1)*mp.cos(t)
                                for w,t in zip(f,ph)] for i in range(k+1)]))
    def res(*z):
        a=inv*mp.matrix([eps**(n-2*i-1)*z[i] for i in range(k)]+[1])
        y=z[k:]
        values=[sum(a[j]*mp.sin(f[j]*eps*s-ph[j]) for j in range(k+1))/eps**n for s in y]
        slopes=[sum(a[j]*f[j]*mp.cos(f[j]*eps*s-ph[j]) for j in range(k+1))/eps**(n-1) for s in y[:-1]]
        return values+slopes
    ans=mp.findroot(res, p+nodes, tol=mp.mpf('1e-55'))
    x2=d**3*(3*m*m+3*m+1 if k==1 else m*m)/12
    val=mp.mpf('.5')-eps*ans[2*k]/mp.pi
    expansion=mp.mpf('.5')+(eps*d-eps**3*x2)/mp.pi
    return val, val-expansion

mp.mp.dps=85
for m, k in ((1,2),(2,1),(2,2),(3,2),(3,3),(6,4)):
    for eps in map(mp.mpf, ('.025','.0125')):
        length,error=gap(m,k,eps)
        print(f'm={m} K={k} eps={mp.nstr(eps,5):>6}: NM={mp.nstr(length,23)}; error={mp.nstr(error,8)}')
