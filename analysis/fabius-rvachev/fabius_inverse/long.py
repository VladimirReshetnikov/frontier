"""Ball enclosures of b_* D_m at y = F(2^-n) even when m is much larger than n.
The relative errors of the asymptotic approximations are floating point.
"""
from exact import moments,cdf
from quantile import mp,constants,carrier,phase_derivatives
from flint import ctx,arb
from math import factorial
mp.dps=75
def row(n,m):
    ctx.prec=3*m+10*n+150
    tab=moments(n)
    def F(j):
        a,b=cdf(1,j,tab)
        return arb(a)/arb(b)
    a,b=cdf(1,n,tab)
    logy=mp.log(int(a))-mp.log(int(b))
    y=F(n)
    alpha=y/(2*F(n-1))
    B=[arb(1)]+[F(n-j)*2**(j*(j+1)//2)*alpha**j/(y*factorial(j)) for j in range(2,n+1)]
    R=[arb(1)]
    for i in range(1,m):
        R.append(sum(((1-m)*j-i)*B[j]*R[i-j] for j in range(1,min(i,n-1)+1))/i)
    value=(-1)**(m-1)*R[-1]
    assert value>0 and value.rel_accuracy_bits()>120
    p=carrier(logy)
    L,C=constants(mp.dps)
    a,b=cdf(1,n-1,tab)
    bs=mp.exp(-p*L+L+mp.log(int(a))-mp.log(int(b))-logy)
    exact=mp.mpf(value.mid().str(50,radius=False))/bs
    v=-mp.log(m)/p
    f,df=phase_derivatives(p-v/L,1)
    Q=-v/2-v*v/(2*L)+f
    dQ=-mp.mpf('0.5')-v/L-df
    Pi=mp.rf(1-1/p,m-1)/mp.factorial(m-1)
    approx=Pi*(1-(Q+dQ)/p)
    print('n =',n,'m =',m,'p =',mp.nstr(p,10),'b_* D_m =',value.str(13),
          'D_m =',mp.nstr(exact,10),'Pi rel err',mp.nstr(Pi/exact-1,6),
          'corrected rel err', mp.nstr(approx/exact-1,6),flush=True)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    for n in (8,16,32,64,128):
        row(n,1024)
    row(16,4096)
