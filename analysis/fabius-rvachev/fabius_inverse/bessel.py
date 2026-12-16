"""Interval verification of the first missed alternating sign at dyadic quantiles.
Double both the inverse series and the reciprocal derivative by Newton's method.
"""
from flint import ctx,arb,arb_series
from exact import moments
from math import comb
from mpmath import mp
mp.dps=45

def run(n,prec=480):
    ctx.prec=prec
    _,E=moments(n+1)
    ratio=arb(E[n+1])/(2**(n-1)*(n+1)*E[n])
    N=1+int(float(3/ratio))
    A=[arb(0)]+[(-1)**(i-1)*comb(n,i)*arb(E[n-i])/(E[n]*2**i)
                for i in range(1,n+1)]
    dA=[i*A[i] for i in range(1,n+1)]
    def poly(a,s):
        b=arb_series([a[-1]])
        for r in reversed(a[:-1]):
            b=b*s+r
        return b
    k=1
    U=[arb(0)]
    V=[1/A[1]]
    while k<=N:
        ctx.cap=min(2*k,N+1)
        u,v=arb_series(U),arb_series(V)
        delta=(arb_series([0,1])-poly(A,u))*v
        U.extend(delta[i] for i in range(k,ctx.cap))
        if ctx.cap<=N:
            delta=(1-poly(dA,arb_series(U))*v)*v
            V.extend(delta[i] for i in range(k,ctx.cap))
        k*=2
    i=1
    while i<=N and U[i]>0:
        i+=1
    print('n',n,'r',ratio.str(10),'tested through',N,flush=True)
    if n%2:
        assert i<=N and U[i]<0,(i,N,U[min(i,N)])
        print('first failure',i,'scaled', (ratio*i).str(12), 'neighbors',
              U[i-1].str(8),U[i].str(8),flush=True)
    else:
        assert i>N,(i,N,U[min(i,N)])
    for x in (1,2,3):
        m=int(round(float(x/ratio)))
        t=mp.mpf(m)*int(E[n+1])/(2**(n-1)*(n+1)*int(E[n]))
        norm=U[m]*(n*m)*arb(m)**(arb(1)/n)/2
        target=mp.besselj(0,t) if n%2 else mp.besseli(0,t)
        print('m',m,'normalized',norm.str(9),'model',mp.nstr(target,9),flush=True)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    for n in range(3,11):
        run(n)
    j=mp.besseljzero(0,1)
    K=-j/2*mp.diff(lambda x:mp.diff(lambda nu:mp.besselj(nu,x),0,2),j)
    print('J_0 first zero',mp.nstr(j,16),'K',mp.nstr(K,16),
          'shift',mp.nstr(-K/mp.diff(lambda x:mp.besselj(0,x),j),16))
