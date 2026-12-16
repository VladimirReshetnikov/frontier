"""Exact rational sanity checks of the identities used in the proof."""
from fractions import Fraction as Q
from math import comb, factorial

def fourier_coefficients(n):
    k = (n-1)//2
    return [Q((-1)**j*comb(n,k-j), 2**(n-1)) for j in range(k+1)]

def functional(a):
    """Return the functional L divided by pi."""
    return -sum(j*t for j,t in enumerate(a))/2

def sine_taylor(a, j):
    return sum(t*(2*i+1)**(2*j+1) for i,t in enumerate(a))*Q((-1)**j,factorial(2*j+1))

def angular_moment(n, p):
    """Average of cos^p over the n odd-root angles; no trig numerics."""
    return sum(((-1)**(a//n))*comb(p,j) if a>=0 else
               ((-1)**(-a//n))*comb(p,j)
               for j in range(p+1) if (a:=p-2*j)%n==0)*Q(1,2**p)

def chebyshev(n):
    prev, cur = [1], [0,1]
    for j in range(2,n+1):
        out = [0]+[2*a for a in cur]
        for i,a in enumerate(prev):
            out[i] -= a
        prev,cur=cur,out
    return cur

def test(k):
    n=2*k+1
    a=fourier_coefficients(n)
    assert [sine_taylor(a,i) for i in range(k+2)] == [0]*k+[1,Q(-n,6)]
    c, cm=functional(a),functional(fourier_coefficients(n-2))
    assert c==Q(comb(2*k,k),4*2**(n-1))
    assert cm/c==(0 if n==3 else Q(n-1,n-2))
    q=sum(j*t*(2*j+1)**2 for j,t in enumerate(a))/4
    assert 2*q==n*(n-1)*cm-n*n*c
    T=chebyshev(n)
    assert T[n]==2**(n-1) and Q(T[n-2],T[n])==Q(-n,4)
    assert all(angular_moment(n,p)==0 for p in range(1,n,2))
    assert angular_moment(n,2)==Q(1,2)
    assert angular_moment(n,n+2)==Q(-(n+2),2**(n+1))
    # The weighted Q(y) divided by c*d^2, using d^n=2^(n-1)c.
    moment=(Q(-n,6)*n*2**(n-1)*angular_moment(n,n+2)
            +q/c*n*angular_moment(n,2)
            +Q(-n,4)*n*(cm/c+Q(n-2,6)))
    assert -moment/(n*n)==Q(7 if n==3 else 1,12)

for k in range(1,41):
    test(k)
print("Exact rational Fourier, Chebyshev, and correction identities passed for K=1..40.")
