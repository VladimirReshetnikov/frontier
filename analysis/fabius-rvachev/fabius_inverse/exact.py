"""Integer-only dyadic CDF and independent inverse certificate.
The accelerated fmpz backend is optional. Python int suffices.
"""
try:
    from flint import fmpz as Z
except ImportError:
    Z=int
from math import factorial
from functools import lru_cache

@lru_cache(maxsize=8)
def moments(N):
    D=Z(factorial(N+1))
    for j in range(1,N+1): D*=2**j-1
    E=[D]
    for j in range(1,N+1):
        a=Z(0)
        b=1
        for k in range(j):
            a+=b*E[k]
            b=b*(j+1-k)//(k+1)
        q,r=divmod(a,(j+1)*(2**j-1))
        if r: raise ArithmeticError('moment denominator')
        E.append(q)
    return D,E

def cdf(m,N,tab=None):
    """Unreduced pair numerator, denominator of F(m*2^-N)."""
    if not 0<=m<=2**N: raise ValueError('use the CDF support')
    D,E=tab or moments(N)
    step,sign,f,total=0,1,1,Z(0)
    while m:
        k=N-step
        if 2*m>1<<k:
            # E(t-X)^step, times D*2^(k*step), by Horner.
            a=Z(0)
            b=1
            for i in range(step+1):
                a=m*a+((b*E[i])<<(k*i))
                b=-b*(step-i)//(i+1)
            shift=N*N-step*(step-1)//2-k*step
            total+=sign*((a*(factorial(N)//f))<<shift)
            sign*=(-1)**(step+1)
            m=(1<<k)-m
        step+=1
        f*=step
    return total,(D*factorial(N))<<(N*N)

def bracket(m,N,power):
    tab=moments(N)
    n,d=cdf(m,N,tab)
    u,v=cdf(m+1,N,tab)
    assert d==v and n*10**power<d<u*10**power
    return n,d,u

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    for N in range(1,13):
        D,E=moments(N)
        n,d=cdf(1,N)
        assert n*D*factorial(N)*2**(N*(N-1)//2)==d*E[N]
    n,d=cdf(3,3)
    assert 288*n==73*d
    print('Integer dyadic tests passed')
    m=1940680693357306535211860096539954297456681728842341890
    N=432
    bracket(m,N,10000)
    a=m*10**126//(1<<N)
    assert a==(m+1)*10**126//(1<<N)
    assert 10**50<a<2*10**50
    print('Certified: m/2^432 < G(10^-10000) < (m+1)/2^432')
    print('m =',m)
    print('First 51 significant digits =',str(a)[0]+'.'+str(a)[1:],'times 10^-76')
