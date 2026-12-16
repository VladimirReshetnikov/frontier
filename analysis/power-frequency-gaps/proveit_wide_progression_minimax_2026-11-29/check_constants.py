from fractions import Fraction as F
from math import prod, factorial, comb
import sympy as S

def data(K, s):
    n=2*K+1
    lam=[s+j for j in range(K+1)]
    z=[x*x for x in lam]
    w=[prod(z[0]-z[a] for a in range(1,K+1))/prod(z[j]-z[a] for a in range(K+1) if a!=j) for j in range(K+1)]
    b=[w[j]/lam[j] for j in range(1,K+1)]
    assert all(sum(w[j]*z[j]**i for j in range(K+1))==0 for i in range(K))
    A=(-1)**K*sum(w[j]*z[j]**K for j in range(K+1))/factorial(n)
    assert A==prod(j*(j+2*s) for j in range(1,K+1))/factorial(n)
    B=1+s*sum(b)
    return A,B

for K in range(1,10):
    n=2*K+1
    A,B=data(K,F(0))
    assert A==F(factorial(K)**2,factorial(n)) and B==1
    for m in (1,2,3,5,17,100):
        A,B=data(K,F(1,2*m))
        new=2**(n-1)*B/A
        old_pi_free=F(comb(2*K,K)*factorial(n),4*m*prod(1+m*j for j in range(n)))
        assert new*(F(2*m)**(-n))/2 == old_pi_free

x=S.symbols('x')
for K in range(1,10):
    n=2*K+1
    assert S.Poly(S.chebyshevt(n,x),x).LC()==2**(n-1)
print("Exact rational calibration passed for K=1..9 and six even resonances each, plus all nine infinite-ratio limits.")
