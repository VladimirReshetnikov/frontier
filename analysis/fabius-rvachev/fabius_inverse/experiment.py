"""Power-expansion tests against dyadic CDF values and the bracket of exact.py.
The printed approximation errors use mpmath, not ball arithmetic.
"""
from quantile import *
from exact import moments
mp.dps=90
def row(n,logy,x,J):
    p=carrier(logy)
    T=coeffs(p,J)
    u=p
    print('n =',n, 'p =',mp.nstr(p,15))
    for j in range(J+1):
        if j in [0,1,2,3,4,6,8,12,16,20,24,28,32]:
            print('%2d'%j,mp.nstr(u*mp.power(2,-p)/x-1,9))
        if j<J: u+=T[j]/p**j
for n in (16,32,64,128,256):
    d,e=moments(n)
    logy=mp.log(int(e[n]))-mp.log(int(d))-mp.loggamma(n+1)-n*(n-1)//2*mp.log(2)
    row(n,logy,mp.power(2,-n),12)
m=1940680693357306535211860096539954297456681728842341890
row('10^-10000',-10000*mp.log(10),(mp.mpf(m)+mp.mpf('0.5'))*mp.power(2,-432),32)
print('Independent Fourier normalization checks')
L,C=constants(mp.dps)
for t in [mp.zero,mp.mpf('0.375'),mp.mpf('0.729')]:
    u=mp.power(2,t)
    first=mp.fsum(mp.log(-mp.expm1(-u*mp.power(2,-i))/(u*mp.power(2,-i))) for i in range(1,370))
    tail=mp.fsum(mp.log1p(-mp.exp(-u*2**i)) for i in range(11))
    d=first+tail-(-L*t*t/2+L*t/2+C+mp.log(2*mp.pi)/2+phase_derivatives(t,0)[0])
    print('phase',t,'absolute error',mp.nstr(abs(d),6))
    assert abs(d)<mp.mpf('1e-82')
