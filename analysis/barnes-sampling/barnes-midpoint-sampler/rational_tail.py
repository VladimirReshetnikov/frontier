"""Exact midpoint rational sampler for the third log derivative of Barnes G."""
from fractions import Fraction as F
from math import comb
from functools import lru_cache


def inner(a, b, mu, shift=0):
    return sum(x*y*mu[i+j+shift] for i,x in enumerate(a) for j,y in enumerate(b))


@lru_cache(None)
def coefficients(m=11):
    """Return P, Q in ascending order, with R(a) = a*P(a^2)/Q(a^2)."""
    mu = [F(1)]
    for i in range(1, 2*m):
        mu.append(-sum(F(comb(2*i, 2*j), (2*(i-j)+1)*(-4)**(i-j))*mu[j]
                       for j in range(i)))
    p, prev = [F(1)], []
    for _ in range(m):
        h = inner(p, p, mu)
        assert h>0
        alpha = inner(p, p, mu, 1)/h
        beta = h/inner(prev, prev, mu) if prev else 0
        prev, p = p, [x-alpha*y-beta*z
                      for x,y,z in zip([0]+p, p+[0], prev+[0,0])]
    q = [(-1)**(i+m)*a for i,a in enumerate(p)]
    num = [sum(q[k]*mu[k-1-j]*(-1)**(k-j-1) for k in range(j+1, m+1))
           for j in range(m)]
    return num,q


def plus(*ps):
    return [sum(p[i] for p in ps if i<len(p)) for i in range(max(map(len,ps)))]


def times(*ps):
    out = [1]
    for p in ps:
        a = [0]*(len(out)+len(p)-1)
        for i,x in enumerate(out):
            for j,y in enumerate(p):
                a[i+j] += x*y
        out = a
    return out


def power(x, n):
    """Coefficients of (x+y)^n in y."""
    return [comb(n,k)*x**(n-k) for k in range(n+1)]


def deriv(p):
    return [i*x for i,x in enumerate(p) if i]


def poly(p, a):
    return sum(x*a**j for j,x in enumerate(p))


def shift(p,a,d):
    return plus(*[times([x],power(a,2*i+d)) for i,x in enumerate(p)])


def certify(m=11, rows=16, order=32, bits=130):
    a = F(2*rows+1,2)
    p,q = coefficients(m)
    assert min(q)>0
    q0,q1 = shift(q,a,0),shift(q,a+1,0)
    p0,p1 = shift(p,a,1),shift(p,a+1,1)
    t = power(a+F(1,2),2)
    den = times(t,q0,q1)
    e = plus(times(q0,q1),times([-1],t,p0,q1),times(t,p1,q0))
    assert e[0]>0 and not any(e[1:]) and e[0]==poly(q,F(1,4))**2
    h = order
    w,z = power(a,h),power(a+1,h)
    rhs = times([a**h/2**bits],plus(z,times([-1],w))[:-1],den,den)
    g = times([e[0]],w,z)
    upper = plus(rhs,times([-2],den,g))
    lower = plus(rhs,times([2],den,g),times([0,-1],deriv(den),g))
    assert min(upper)>0 and min(lower)>0
    return len(upper),len(lower)


def sample(x):
    """Return the approximation rounded to the 2^-129 grid."""
    x = F(x)
    if x<1:
        raise ValueError("x must be at least one")
    a = x+F(31,2)
    g = a*a
    p,q = coefficients()
    u,v = poly(p,g),poly(q,g)
    diff = u/v+2*g*(poly(deriv(p),g)*v-u*poly(deriv(q),g))/v**2
    result = sum(2*(n+1)/(x+n)**3 for n in range(16))+2*a*u/v+(x-1)*diff
    return F(round(result*2**129),2**129)


if __name__=='__main__':
    import sys
    print("Positive coefficients in both certificates", certify())
    print(sample(sys.argv[1] if len(sys.argv)>1 else 1))
