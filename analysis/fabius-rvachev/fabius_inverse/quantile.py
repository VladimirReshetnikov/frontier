"""Inverse Fabius asymptotics. Pure mpmath, working with log probabilities.
Polynomials and all formal series are stored low degree first.
Example: python quantile.py 10000 -J 8     computes G(10^-10000).
"""
from mpmath import mp
from math import factorial,comb
from functools import lru_cache

@lru_cache(None)
def constants(dps):
    L=mp.log(2)
    C=(6*mp.euler**2+12*mp.stieltjes(1)-mp.pi**2)/(12*L)-L/12-mp.log(2*mp.pi)/2
    return L,C

def lp(p):
    L,C=constants(mp.dps)
    return -L*p*p/2+(1+L/2)*p-mp.log(p)/2+C

def carrier(logy):
    L,C=constants(mp.dps)
    beta=1/L+mp.mpf('0.5')
    if logy>=lp(beta):
        raise ValueError("log probability is outside the endpoint branch")
    p=beta+mp.sqrt(max(1,-2*logy/L))
    for _ in range(30):
        q=p-(lp(p)-logy)/(-L*p+1+L/2-1/(2*p))
        if abs(q-p)<mp.eps*10*p: return q
        p=q
    raise ArithmeticError("carrier failed")

@lru_cache(None)
def mode(k,dps):
    s=-2j*mp.pi*k/mp.log(2)
    return -mp.gamma(s)*(1+mp.zeta(1+s,2))/mp.log(2)

def phase_derivatives(p,n):
    """Return (d/dp / log(2))^j Psi(p), 0<=j<=n."""
    L,C=constants(mp.dps)
    out=[mp.zero]*(n+1)
    k=1
    while True:
        w=2*mp.pi*k/L
        v=2*mode(k,mp.dps)*mp.expjpi(2*k*mp.frac(p))
        for j in range(n+1):
            out[j]+=v.real
            v*=1j*w
        if k>n/10+2 and 10*w**n*(4+mp.log(w+1))*mp.exp(-mp.pi*w/2)<mp.eps:
            return out
        k+=1

def plus(A,B,c=1):
    z=A+[mp.zero]*max(0,len(B)-len(A))
    for j,x in enumerate(B): z[j]+=c*x
    return z

def times(A,B,n=None):
    z=[mp.zero]*min(len(A)+len(B)-1, n+1 if n is not None else len(A)+len(B))
    for i,x in enumerate(A[:len(z)]):
        for j,y in enumerate(B[:len(z)-i]): z[i+j]+=x*y
    return z

def forward(p,J):
    """The ripple and P_1,...,P_(J-1), using the exponential of log B."""
    L,_=constants(mp.dps)
    n=2*(J-1)
    f=phase_derivatives(p,n)
    # Taylor series of log(1+h) and of log B(1+h).
    logz=[mp.zero]+[mp.mpf((-1)**(j-1))/j for j in range(1,n+1)]
    A=plus([mp.zero],logz,mp.mpf('0.5'))
    A=plus(A,times(logz,logz,n),-1/(2*L))
    power=[mp.one]
    for j in range(1,n+1):
        power=times(power,logz,n)
        A=plus(A,power,f[j]/factorial(j))
    B=[mp.one]
    for i in range(1,n+1):
        B.append(mp.fsum(j*A[j]*B[i-j] for j in range(1,i+1))/i)
    jets=[[mp.mpf(factorial(i))*B[i-j]/factorial(j) for j in range(i+1)] for i in range(n+1)]
    # U_j = W_j(partial) applied to B(z) exp(t(z-1)).
    W=[mp.one]
    U=[[mp.one]]; logU=[[mp.zero]]; P=[[mp.zero]]
    for j in range(1,J):
        prev=W+[mp.zero,mp.zero]
        W=[mp.zero]+[(-k*prev[k]-(prev[k-1] if k else 0))/(k+1) for k in range(2*j)]
        V=[mp.zero]
        for k,t in enumerate(W): V=plus(V,jets[k],t)
        U.append(V)
        for i in range(1,j): V=plus(V,times(logU[i],U[j-i]),-mp.mpf(i)/j)
        logU.append(V)
        P.append(V[:j+2])
        if j%2: P[j][0]-=mp.bernoulli(j+1)/(j*(j+1))
    return f[0],P

def coeffs(p,J,s=0):
    f,P=forward(p,J)
    T=[s-f]
    for j in range(1,J):
        d=mp.zero
        for k in range(1,j+1):
            h=j-k
            val=[mp.zero]
            for x in reversed(P[k]): val=plus(times(val,T,h),[x])
            if len(val)>h: d-=val[h]
        T.append(d)
    return T

def quantile(logy,J=6):
    p=carrier(logy)
    T=coeffs(p,J)
    return mp.power(2,-p)*(p+mp.fsum(t/p**j for j,t in enumerate(T)))

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('exponent',help='positive r in y = 10^(-r)')
    ap.add_argument('-J',type=int,default=6,help='number of displacement coefficients')
    ap.add_argument('--digits',type=int,default=36)
    args=ap.parse_args()
    if args.J<1 or args.digits<5: ap.error('use J>=1, digits>=5')
    mp.dps=args.digits+20+2*args.J+len(args.exponent)
    logy=-mp.mpf(args.exponent)*mp.log(10)
    p=carrier(logy)
    T=coeffs(p,args.J+1)
    x=mp.power(2,-p)*(p+mp.fsum(t/p**j for j,t in enumerate(T[:-1])))
    print('p =',mp.nstr(p,args.digits))
    print('G estimate =',mp.nstr(x,args.digits))
    print('first omitted relative contribution (diagnostic only) =',mp.nstr(T[-1]/p**(args.J+1),9))
