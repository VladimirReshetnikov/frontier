"""Direct n! and shifted Gamma expansions of F(2**-n). Run with verify.py nearby.
Uses Taylor derivatives at z=1 and the polynomial generator, never log of
the desired asymptotic series. Defaults to a short run. --full repeats.
"""
from verify import *
from math import comb
def calc(dps,K,ns):
    mp.dps=dps
    L=mp.log(2)
    C,sp=spectrum(K)
    _,_,R,_=geometry()
    out=[]
    for original,balanced in [(q,h) for q in ns for h in [False,True]]:
        k0=original.bit_length()-1 if balanced else 0
        n=original+k0
        N=int(mp.floor(n*R))
        tau=mp.log(n)/L-k0
        phase=tau%1
        weights=[c*mp.expjpi(2*(k+1)*phase) for k,c in enumerate(sp)]
        psi=2*mp.fsum(c.real for c in weights)
        A=mp.exp(C+mp.log(2*mp.pi)/2+psi+L*tau*(1-tau)/2)
        exact=mp.mpf(ref[original].numerator)/ref[original].denominator
        lead=A*mp.power(2,k0*(k0+1)//2-original*(original-1)//2)/factorial(n)
        print('n',original,'p',n,'tau',mp.nstr(tau,10),'F',mp.nstr(exact,17),'N',N,flush=True)
        D=2*N
        # psi(phase+log(1+u)/L) via generalized binomial series
        coeff=[mp.zero]
        freq=[2j*mp.pi*(k+1)/L for k in range(K)]
        for j in range(1,D+1):
            weights=[c*(v-j+1)/j for c,v in zip(weights,freq)]
            coeff.append(2*mp.fsum(c.real for c in weights))
        for shift in ([mp.zero] if balanced else [mp.zero,tau]):
            # log D(1+u), including -log^2(1+u)/(2L)
            harm=mp.zero
            diff=[]
            der=[mp.one]
            for j in range(1,D+1):
                diff.append(j*coeff[j]+(-1)**(j-1)*(shift-tau+mp.mpf('0.5')+harm/L))
                der.append(mp.fdot(diff,der[::-1])/j)
                harm+=mp.one/j
            der=[v*factorial(j) for j,v in enumerate(der)]
            # exp(-w)(1+uw)^(1/u+shift): (1+uw) d/dw P=u(shift-w)P
            # p[k] is coefficient of w^k at this order.
            p=[mp.one]
            series=[mp.one]
            for j in range(1,N):
                old=p+[mp.zero]*2
                p=[mp.zero]+[(shift*old[k]-(old[k-1] if k else 0)-k*old[k])/(k+1)
                              for k in range(2*j)]
                series.append(mp.fdot(p,der[:2*j+1]))
            main=lead*mp.power(n,shift)*mp.factorial(n)/mp.gamma(1+n+shift)
            errs=[main/exact*mp.fsum(series[j]/mp.mpf(n)**j for j in range(m))-1
                  for m in (1,2,3,N)]
            print('  ',('bounded' if balanced else 'shifted' if shift else 'integer'),'relative errors for 1,2,3,N terms:',
                  *[mp.nstr(x,12) for x in errs],flush=True)
            assert abs(series[1]-shift*der[1]+der[2]/2)<mp.eps*1000
            out.extend(errs)
    return out
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true')
    full=parser.parse_args().full
    ns=[8,16,32,50,64,100,128] if full else [8,16,32]
    ref=dyadics(max(ns))
    first=calc(140,80,ns)
    if full:
        second=calc(195,108,ns)
        change=max(abs((x-y)/y) for x,y in zip(first,second))
        print('maximum relative change',mp.nstr(change,6))
        assert change<mp.mpf('1e-16')
