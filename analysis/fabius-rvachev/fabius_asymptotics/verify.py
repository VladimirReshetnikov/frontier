"""Reproduce the numerical tables. Python 3.10+, mpmath 1.3.0.
Use --full for the independent precision repeat and the larger tables.
No networking. Exact rational reference values, floating-point comparisons.
"""
import argparse
from fractions import Fraction as Q
from math import factorial
from mpmath import mp

def dyadics(n):
    # mu_k = E X^k. Use 2X = U + X' and symmetry.
    m = [Q(1)]
    from math import comb
    for j in range(1,n+1):
        m.append(sum(comb(j,k)*m[k]/(j+1-k) for k in range(j))/(2**j-1))
    return [p/(factorial(j)*2**(j*(j-1)//2)) for j,p in enumerate(m)]

def geometry():
    a = mp.pi/2
    y = mp.findroot(lambda s: 1+mp.log(s)+s*(s-a), (.5,.8))
    t = 1+mp.log(y)+1j*(a-y)
    return y,t,abs(t),1+mp.log(a)

def spectrum(K):
    L = mp.log(2)
    C = (6*mp.euler**2 + 12*mp.stieltjes(1) - mp.pi**2)/(12*L)-7*L/12-mp.log(mp.pi)/2
    w = -2j*mp.pi/L
    f = [(-mp.gamma(w*k)*mp.zeta(1+w*k,method='euler-maclaurin')/L) for k in range(1,K+1)]
    return C, f

def coefficients(N,theta,sp):
    # Coefficients in the logarithmic coordinate v. Scale-free Taylor
    # series, with an extra constant Fourier mode only in main.
    C,f = sp
    L = mp.log(2)
    modes = [c*mp.expjpi(2*(k+1)*theta) for k,c in enumerate(f)]
    psi = 2*mp.fsum(z.real for z in modes)
    K = len(f)
    freq = [(k+1)*2*mp.pi/L for k in range(K)]
    D = 2*N
    logg = [mp.zero]
    for j in range(1,D+1):
        modes = [1j*m*r/j for m,r in zip(modes,freq)]
        logg.append(2*mp.fsum(z.real for z in modes))
    logg[1] += mp.mpf('0.5')
    logg[2] -= 1/(2*L)
    # P_0 = exp(logg) / sqrt(H), H=2(exp(v)-1-v)/v^2
    H = [mp.mpf(2)/factorial(k+2) for k in range(D+1)]
    Hprime = [j*H[j] for j in range(1,D+1)]
    logH = []
    for j in range(1,D+1):
        logH.append(Hprime[j-1]-mp.fdot(H[1:j],logH[::-1]))
    deriv = [j*logg[j]-logH[j-1]/2 for j in range(1,D+1)]
    p = [mp.one]
    for j in range(1,D+1):
        p.append(mp.fdot(deriv[:j],p[::-1])/j)
    mass,logs = [mp.one],[mp.zero]
    fac = 1
    for n in range(1,N+1):
        # In-place division by H.
        for j in range(1,D+1):
            p[j] -= mp.fdot(H[1:j+1],p[j-1::-1])
        fac *= -(2*n-1)
        mass.append(p[2*n]*fac)
        logs.append(mass[n]-mp.fsum(j*logs[j]*mass[n-j] for j in range(1,n))/n)
    return C+psi,mass,logs

def rows(level,full,values):
    dps,K = [(115,65),(160,92)][level]
    mp.dps=dps
    y,t,R,B = geometry()
    print('precision',dps,'Fourier cutoff',K,flush=True)
    print('y*, t*, R, T:',*[mp.nstr(z,25) for z in (y,t,R,B)])
    sp = spectrum(K)
    L = mp.log(2)
    bound = 128 if full else 32
    N = int(mp.ceil(mp.mpf('1.28')*bound))
    q,m,a = coefficients(N,mp.zero,sp)
    print('first four log coefficients at zero:',*[mp.nstr(x,17) for x in a[1:5]])
    result=[]
    for lam in (8,16,32,64,128):
        if lam>bound: break
        j = lam - (lam.bit_length()-1)
        p = values[j]
        ref = mp.log(mp.mpf(p.numerator)/p.denominator)
        main = -L*lam**2/2+(1+L/2)*lam-mp.log(lam)/2+q
        def residual(n):
            return ref-main-mp.fsum(a[k]/mp.mpf(lam)**k for k in range(1,n))
        n = int(mp.floor(R*lam))
        other = int(mp.floor(mp.pi**2/8*lam))
        errors = [residual(i) for i in (1,3,n,other)]
        mr = mp.expm1(ref-main)-mp.fsum(m[k]/mp.mpf(lam)**k for k in range(1,n))
        print('lambda, dyadic index, N, Nalt, signed log errors (1,3,N,Nalt), mass error at N')
        print(lam,j,n,other,*[mp.nstr(e,13) for e in errors+[mr]],flush=True)
        result.extend(errors+[mr])
    print('n, scaled mass, scaled log, log root (n! normalization)')
    for n in [5,10,20,40,60,80,100,120,140,160]:
        if n>N: break
        f=R**n/mp.rf(mp.mpf('0.5'),n)
        print(n,*[mp.nstr(x,12) for x in [m[n]*f,a[n]*f,(abs(a[n])/factorial(n))**(mp.one/n)]])
    result.extend([m[n]*R**n/mp.rf(mp.mpf('0.5'),n) for n in range(1,N+1)])
    result.extend([a[n]*R**n/mp.rf(mp.mpf('0.5'),n) for n in range(1,N+1)])
    # An independent, nonintegral Lambert phase.
    j = 40
    lam = -mp.lambertw(-L*mp.power(2,-j),-1)/L
    q1,_,a1 = coefficients(15,lam%1,sp)
    v=values[j]
    err=mp.log(mp.mpf(v.numerator)/v.denominator)+L*lam**2/2-(1+L/2)*lam+mp.log(lam)/2-q1
    print('j=40, lambda, A1, error after 15 corrections:',mp.nstr(lam,15),mp.nstr(a1[1],15),
          mp.nstr(err-mp.fsum(a1[k]/lam**k for k in range(1,16)),14))
    result.extend(a1[1:])
    assert abs(a1[1]-mp.mpf('0.7629490545')) < mp.mpf('5e-10')
    return result

if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('--full',action='store_true')
    full=args.parse_args().full
    values=dyadics(121 if full else 40)
    assert values[1:3]==[Q(1,2),Q(5,72)]
    low=rows(0,full,values)
    if full:
        high=rows(1,full,values)
        worst=max(abs((x-y)/y) for x,y in zip(low,high))
        print('Maximum relative change in compared nonzero values:',mp.nstr(worst,8))
        assert worst < mp.mpf('1e-15')
