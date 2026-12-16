"""Compare four exact Stirling coefficient computations with the defining sums."""
from fractions import Fraction as Q
from math import factorial, comb, prod


def power(c, a, k):
    # g = f^a with f(0)=1, using f g' = a f' g
    b = [Q(1)]
    for j in range(1,k+1):
        b.append(sum(((a+1)*i-j)*c[i]*b[j-i] for i in range(1,j+1))/j)
    return b[k]


def triple(n):
    pref = Q(prod(range(1,6*n+2,2)), factorial(2*n)*4**n)
    return pref*sum(Q(comb(2*n,k)*2**k*comb(k,j)*comb(j,i)*(-1)**i*i**(2*n+k+j),
                      (2*n+2*k+1)*factorial(2*n+k+j))
                    for k in range(2*n+1) for j in range(k+1) for i in range(j+1))


def verify(limit=16):
    c = [Q(1)]
    for i in range(1,2*limit+1):
        c.append(c[-1]/(i+2)-sum((c[j]*c[i-j] for j in range(1,i)),Q(0))/2)
    # Q(t) from 2(r log(sinh(r)/r))'/r^2, t=r^2
    f = [Q(1,factorial(2*i+1)) for i in range(limit+2)]
    log = [Q(0)]
    for j in range(1,limit+2):
        log.append(f[j]-sum((i*log[i]*f[j-i] for i in range(1,j)),Q(0))/j)
    g = [2*(2*j+3)*log[j+1] for j in range(limit+1)]
    assert g[0]==1
    for n in range(limit+1):
        a = -Q(2*n+1,2)
        fac = prod(range(1,2*n,2))
        x = triple(n)
        assert x==fac*(2*n+1)*c[2*n]
        assert x==fac*power(g,a,n)
        assert x==fac*power([Q(2,factorial(j+2)) for j in range(2*n+1)],a,2*n)
        assert x==fac*power([Q(2*(-1)**j,j+2) for j in range(2*n+1)],a,2*n)
    print(f"Five exact formulas agree for n = 0 through {limit}.")


if __name__=="__main__":
    verify()
