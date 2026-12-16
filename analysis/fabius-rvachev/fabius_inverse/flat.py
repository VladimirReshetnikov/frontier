"""Numerical check of the signed dyadic correction by scaled Taylor inversion.
All derivatives at the center are obtained from exact integer dyadic values.
"""
from exact import cdf,moments
from quantile import carrier,mp
from math import factorial

def sample(N,side):
    k=5*N//4
    m=4*k+side
    mp.dps=100+int(4*N*mp.log10(N))
    tab=moments(N+2)
    def F(i,j):
        a,b=cdf(i,j,tab)
        return mp.mpf(int(a))/int(b)
    y=F(m,N+2)
    with mp.workdps(65):
        p=carrier(mp.log(y))
    assert p<=N
    # Polynomial at d=k/2^N and target X_N near x=(4k+side)/2^(N+2).
    step=mp.power(2,-N-2)
    B=[F(k,N)]
    for j in range(1,N+1):
        h=N-j
        block,r=divmod(k,2**(h+1))
        val=(-1)**block.bit_count()*F(min(r,2**(h+1)-r),h)
        B.append(val*mp.power(2,j*(j+1)//2)*step**j/factorial(j))
    def deriv(z,j):
        return mp.fsum(b*z**(i-j)*factorial(i)/factorial(i-j)
                       for i,b in enumerate(B) if i>=j)
    sig=(-1)**(k.bit_count() if side>0 else N+1+(k-1).bit_count())
    assert abs((y-deriv(side,0))/(sig*F(1,N+2))-1)<mp.mpf('1e-50')
    z=mp.mpf(side)
    for _ in range(5):
        z-=(deriv(z,0)-y)/deriv(z,1)
    assert abs(z-side)<mp.mpf('1e-5')
    r=abs(z)*step
    q=mp.findroot(lambda v: v-mp.log(v,2)+mp.log(r,2),N+mp.log(N,2)+2)
    aq=mp.power(2,-q)
    # Evaluate the residual CDF at r by its polynomial at step.
    # The flat remainder at distance |r-step| is negligible in this test.
    def tail(j):
        return mp.fsum(mp.power(2,i*(i+1)//2)*F(1,N+2-i)*
                        (r-step)**(i-j)/factorial(i-j) for i in range(j,N+3))
    f=tail(0)
    slope=deriv(z,1)/step
    lam=-sig*f/(slope*aq)
    first=lam*aq
    actual=(side-z)*step
    c2=side*aq*tail(1)/f-aq*deriv(z,2)/(2*slope*step**2)
    obs=(actual/first-1)/lam
    print(N,side,'p',mp.nstr(p,9),'log10 relative error',mp.nstr(mp.log10(abs(actual)/(m*step)),10),
          'c2',mp.nstr(c2,10),'abs discrepancy',mp.nstr(abs(obs-c2),6))
    assert abs(obs-c2)<abs(lam)*10
for n in (16,32,64,128):
    for side in (-1,1): sample(n,side)
