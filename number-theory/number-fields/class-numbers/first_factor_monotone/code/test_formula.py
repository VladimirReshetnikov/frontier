# Sanity test (NOT part of the proof) of the smoothed explicit formula of Proposition 4.1
#   r(q) = m * sum_{n<=x, n=+-1 (q)} eps(n) lam(n) v_x(n)/n + R,   |R| <= rho(q,x)
# against a direct FFT computation of r(q) = log(h_1(q)/G(q)).
import numpy as np, math, sys
from common import primitive_root, rho

def r_fft(q):
    g=primitive_root(q)
    k=np.empty(q-1,dtype=np.float64)
    v=1
    for i in range(q-1):
        k[i]=v; v=v*g%q
    F=np.fft.fft(k)                      # F[j] = sum_k g_k e^{-2 pi i jk/(q-1)}
    odd=F[1::2]
    logh=math.log(2*q)+np.sum(np.log(np.abs(odd)/(2*q)))
    logG=math.log(2*q)+(q-1)/4*math.log(q/(4*math.pi**2))
    return logh-logG, logh

def sieve(N):
    s=np.ones(N+1,dtype=bool); s[:2]=False
    for i in range(2,int(N**0.5)+1):
        if s[i]: s[i*i::i]=False
    return s

def main_term(q,c,isp):
    x=c*q*q; m=(q-1)/2; lx=math.log(x)
    tot=0.0; plus=0.0; minus=0.0
    # primes
    for b in (1,-1):
        n=np.arange(q+b if q+b>1 else 2*q+b, int(x)+1, q)
        n=n[n>1]
        pr=n[isp[n]]
        w=(1-pr*np.log(pr)/(x*lx))/pr
        s=m*np.sum(w)
        if b==1: plus+=s
        else: minus+=s
    # prime powers j>=2
    P=np.nonzero(isp[:int(x**0.5)+1])[0]
    for p in P:
        p=int(p)
        if p==q: continue
        n=p*p; j=2
        while n<=x:
            rr=n%q
            if rr==1 or rr==q-1:
                w=m*(1-n*math.log(n)/(x*lx))/(j*n)
                if rr==1: plus+=w
                else: minus+=w
            n*=p; j+=1
    return plus,minus

if __name__=="__main__":
    qs=[101,257,1009,2003,4001,8191,10007]
    worst=0.0
    for c in (1.0,9.0):
      isp=sieve(int(c*max(qs)**2)+10)
      print('x = %g q^2'%c)
      for q in qs:
        r,logh=r_fft(q)
        pl,mi=main_term(q,c,isp)
        R=r-(pl-mi)
        worst=max(worst,abs(R))
        assert abs(R)<=rho(q,c)
        print(f"  q={q:6d} r={r:+.6f} M+={pl:.6f} M-={mi:.6f}  R={R:+.6f}  rho={rho(q,c):.6f}")
    print('max |R| = %.6f'%worst)
    print('FORMULA TEST PASSED')
