"""Independent finite-word checks for the two moving centers and run energy.
No random sampling. Analytic proofs, including the rare-event law, require none
of these computations. Python >= 3.10, standard library.
"""
from fractions import Fraction as Q
from math import pi, log, sin, log1p, sqrt, exp, fsum, isclose
a=log(2)
def Wlog(u):
    # solve w+log(w)=u without forming an exponentially large argument
    w=u
    for _ in range(9):
        w-=(w+log(w)-u)/(1+1/w)
    return w
def moment(n, k):
    # Fourier moment of 2^n Q_n^2 on Lebesgue measure via transfer
    if n==0: return Q(k==0)
    if k%2==0: return moment(n-1,k//2)
    return -(moment(n-1,(k-1)//2)+moment(n-1,(k+1)//2))/2
def coeffs(n):
    # directly square the length 2^n Thue-Morse polynomial
    seq=[(-1)**i.bit_count() for i in range(2**n)]
    for k in range(2**n+1):
        c=Q(sum(x*y for x,y in zip(seq,seq[k:])),len(seq))
        assert c==moment(n,k)
def runs(m):
    S=0.
    for i in range(1<<m):
        word=f'{i:0{m}b}'
        r=0
        val=0.
        last=''
        run2=0
        run1=0
        for bit in word[::-1]:
            if bit!=last:
                run2+=r*r
                r=0
            r+=1
            val=int(bit)/2+val/2
            last=bit
            run1+=r
        run2+=r*r
        assert 2*run1==run2+m
        # Evaluate the midpoint directly, far from integer singularities
        x=(i+.5)/(1<<m)
        total=0.
        for j in range(m):
            x=x%1.
            total-=log(2*sin(pi*x))
            x*=2
        assert abs(total-a*run1) <= (log(2*pi)+1e-9)*m
        S+=total
    # product of 2 sin over midpoints of a depth-d grid is 2
    assert abs(S/(1<<m) + a*(1-2**(-m)))<1e-11
    print(m,'bits verified, mean negative log =',round(S/(1<<m),11))
for n in range(1,10): coeffs(n)
print('Squared-polynomial Fourier coefficients verified up to n=9.')
for m in (4,8,12,16): runs(m)
for logn in (10,100,1000,1e4,1e6):
    w0=Wlog(logn+log(a))
    for b in (0,log(sqrt(.75))):
        A=log(pi)-a/2-b
        w=Wlog(logn+log(a)-A)
        assert isclose(w+A-w0,log(w0/w),abs_tol=2.e-10)
print('Lambert center identities checked up to log(n)=10^6.')
