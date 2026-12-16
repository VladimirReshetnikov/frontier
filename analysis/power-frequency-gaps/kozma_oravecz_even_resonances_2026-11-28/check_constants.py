"""Exact checks of the sparse coefficients, ODE recurrence and corrections."""
from fractions import Fraction as Q
from math import factorial as fac, comb, prod

def beta_integer_second(u, k):
    return Q(fac(k-1),1)/prod(u+j for j in range(k))

def verify(m,k):
    n=2*k+1
    ls=[1+2*m*j for j in range(k+1)]
    z=[l*l for l in ls]
    sigma=sum(z)
    a=[Q((-1)**k*fac(n),l*prod(w-v for i,v in enumerate(z) if i!=j))
       for j,(l,w) in enumerate(zip(ls,z))]
    u=Q(1,m)
    C=Q(2*fac(n),(2*m)**n*fac(k)**2)
    assert a==[C*(-1)**j*comb(k,j)*beta_integer_second(u+j,k+1)
               for j in range(k+1)]
    for j in range(1,k+1):
        assert j*(j+u+k)*a[j] == (j-1-k)*(j-1+u)*a[j-1]
    S0=sum(a)
    assert S0==Q(comb(2*k,k)*fac(n),2**(n-1)*prod(1+m*j for j in range(n)))
    def odd_taylor(vec,i):
        return sum(t*l**(2*i+1) for t,l in zip(vec,ls))*Q((-1)**i,fac(2*i+1))
    assert [odd_taylor(a,i) for i in range(k+2)] == [0]*k+[1,Q(-sigma,(n+1)*(n+2))]
    b=[a[j]*Q(sigma-z[j],n*(n-1)) for j in range(k+1)]
    assert [odd_taylor(b,i) for i in range(k+1)] == [0]*(k-1)+[1,0]
    S2=sum(t*l*l for t,l in zip(a,ls))
    assert S2/S0 == Q(-1-m*(n-1),n-2)
    assert sigma == Q(n+1,2)*(1+m*(n-1)+Q(m*m*n*(n-1),3))
    # Independent use of the even phase moments and the odd y^(n+2) moment.
    for v in (list(range(k+1)), [0]*k+[(-1)**(k+1)]):
        c=-sum(t*d for t,d in zip(a,v))/2  # c/pi
        assert c>0
        R=sum(t*d*w for t,d,w in zip(a,v,z))/(-2*c)
        q2=sum(t*d*w for t,d,w in zip(a,v,z))/4 # coefficient y^2 divided by pi
        q0=-sum(t*d for t,d in zip(b,v))/2      # constant divided by pi, per p_(K-1)
        avg=(-Q(sigma,(n+1)*(n+2))*(-Q(n+2,4))
             + q2/(2*c) - Q(n,4)*q0/c)
        correction=-avg/n
        assert correction==Q(1,4*n)*(Q(2*sigma,n*n-1)+Q(n-2,n-1)*R)
        if v==list(range(k+1)):
            want=m*m if k>=2 else 3*m*m+3*m+1
            assert correction==Q(want,12)

for m in range(1,15):
    for k in range(1,19):
        verify(m,k)
print("Passed 252 exact sparse coefficient and cubic correction cases, each with two perturbation directions.")
