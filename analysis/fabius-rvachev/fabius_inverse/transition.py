"""First failures of alternating signs. The locator uses mpmath.
The actual sign checks and enclosures use exact dyadic inputs and Arb.
"""
from quantile import constants,lp,carrier,mp
from exact import cdf,moments
from flint import ctx,arb
from math import factorial
mp.dps=60
def sign(k): return (-1)**k.bit_count()

def locate(m):
    L,C=constants(mp.dps)
    def eq(p):
        return mp.log(p)/2-p-C+L*(m-p)*(m-p+1)/2-mp.loggamma(m)
    p=mp.findroot(eq,(m/3,3*m/4))
    k=int(mp.nint(p*mp.power(2,m-p)))
    return min((i for i in range(k-8,k+9) if i%2 and (-1)**m*sign(i//2)==-1),key=lambda i:abs(i-k))

def check(m,k):
    assert 0<k<2**m and k%2 and (-1)**m*sign(k//2)==-1
    ctx.prec=12*m+250
    tab=moments(m)
    def F(i,j):
        n,d=cdf(i,j,tab)
        return arb(n)/arb(d)
    a,b=cdf(k,m,tab)
    p=carrier(mp.log(int(a))-mp.log(int(b)))
    y=arb(a)/arb(b)
    der=[]
    for j in range(1,m+1):
        h=m-j
        block,r=divmod(k,2**(h+1))
        val=sign(block)*F(min(r,2**(h+1)-r),h)
        der.append(val*2**(j*(j+1)//2))
    step=y/der[0]
    B=[arb(1)]+[der[j-1]*step**j/(y*factorial(j)) for j in range(2,m+1)]
    def normalized(q):
        # Coefficients of B(z)^(-q) from the logarithmic derivative.
        R=[arb(1)]
        for n in range(1,q):
            R.append(sum(((1-q)*j-n)*B[j]*R[n-j] for j in range(1,n+1))/n)
        return (-1)**(q-1)*R[-1]
    vals=[normalized(j) for j in range(1,m+1)]
    load=step**m*2**(m*(m+1)//2)/(factorial(m-1)*y)
    print('m',m,'numerator',k, 'p',mp.nstr(p,11),flush=True)
    print('previous minimum',min(vals[:-1]).str(10),'at m',vals[-1].str(10),
          'load',load.str(10),'rest', (vals[-1]+load).str(10),flush=True)
    assert all(t>0 for t in vals[:-1]) and vals[-1]<0
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    for m in (32,64,96,128):
        check(m,locate(m))
