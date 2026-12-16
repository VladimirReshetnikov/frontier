"""Check the convergent approximation at an independently known inverse."""
from quantile import mp,constants,phase_derivatives,carrier,plus,times
from exact import moments
from math import comb, factorial

def data(p,K):
    L,_=constants(mp.dps)
    f=phase_derivatives(p,K-1)
    one=[mp.one]
    ell=[mp.mpf(2)/j if j%2 else mp.zero for j in range(K)]
    logB=plus([mp.zero],ell,mp.mpf('0.5'))
    logB=plus(logB,times(ell,ell,K-1),-1/(2*L))
    power=one
    for i in range(1,K):
        power=times(power,ell,K-1)
        logB=plus(logB,power,f[i]/factorial(i))
    d=[mp.one]
    for i in range(1,K):
        d.append(mp.fsum(j*logB[j]*d[i-j] for j in range(1,i+1))/i)
    return f[0],d

def run(n):
    a,b=moments(n)
    logy=mp.log(int(b[n]))-mp.log(int(a))-mp.loggamma(n+1)-(n*(n-1)//2)*mp.log(2)
    p=carrier(logy)
    f,d=data(p,64)
    print('n',n,'p',mp.nstr(p,15))
    for K in (4,8,16,32,64):
        weights=[mp.fsum(comb(k,h)*d[k] for k in range(h,K))*(-2)**h for h in range(K)]
        factor=mp.exp(f-p)*mp.sqrt(2*mp.pi*p)
        def H(t):
            b=p+t
            return factor*mp.fsum(weights[h]*b**(p+h)/mp.gamma(p+h+1)*
                        mp.hyp1f1(h,p+h+1,-b) for h in range(K))
        t=-f
        for j in range(K):
            t-=mp.log(H(t))
        print('K',K,'relative error',mp.nstr((p+t)*mp.power(2,n-p)-1,9),flush=True)

if __name__=='__main__':
    mp.dps=125
    run(32)
    run(128)
