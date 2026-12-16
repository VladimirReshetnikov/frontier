"""Independent numerical checks for The rational Herglotz integral.

Python 3.9+ and mpmath. Run with python check_symbols.py.
The proofs in the paper do not rely on this diagnostic.
"""
from functools import lru_cache
from math import gcd
from mpmath import mp

mp.dps = 90
log, pi = mp.log, mp.pi
Z = pi**2 / 6
groups = {}


def check(group, value, expected):
    err = abs(value - expected)
    groups.setdefault(group, []).append(err)
    if err > mp.mpf("1e-46"):
        raise ArithmeticError((group, value, expected, err))


@lru_cache(None)
def direct_J(p, q):
    # t = u**q leaves an ordinary integral of smooth real functions.
    return mp.quad(lambda u: q*u**(q-1)*mp.log1p(u**p)/(1+u**q),
                   [0, mp.mpf(".75"), mp.mpf(".96"), 1])


@lru_cache(None)
def direct_F(p, q):
    # The expansion for psi(t) on t>0 has error bounded by the next
    # term. After N, sum the inverse powers by Hurwitz zeta.
    x = mp.mpf(p)/q
    N = max(100, int(mp.ceil(100/x)))
    K = 20
    head = mp.fsum((mp.digamma(x*n)-log(x*n))/n for n in range(1,N+1))
    tail = -mp.zeta(2,N+1)/(2*x)
    tail -= mp.fsum(mp.bernoulli(2*k)*mp.zeta(2*k+1,N+1)/(2*k*x**(2*k))
                    for k in range(1,K+1))
    k = K+1
    remainder = abs(mp.bernoulli(2*k))/(2*k)**2/(x*N)**(2*k)
    if remainder >= mp.mpf("1e-60"):
        raise ArithmeticError(remainder)
    return head + tail


def C(n, a):
    roots = (mp.expjpi(mp.mpf(2*k+1)/n) for k in range(n))
    return mp.fsum(log(1-z)*log(1+z**a) for z in roots)


def T(n, a):
    def chord(k):
        return log(2*mp.sin(pi*(k%n)/n))
    return mp.fsum(chord(k)*chord(a*k) for k in range(1,n))


def L(n):
    x = mp.mpf(1)/n
    return mp.polylog(2,x)+log(x)*mp.log1p(-x)/2


def D(p, q):
    if p == 1:
        return (1-q)*Z
    if p*p % q == 1:
        return D((p*p-1)//q, p)+L(p*p)
    if (p*p+1) % q:
        raise ValueError((p,q))
    c = (p*p+1)//q
    return D(c,p)-L(p*p+1)+Z/p*(mp.mpf(1)/q-mp.mpf(1)/c)


def predicted_F(p, q):
    ell = (T(p,q)-T(q,p)+log(p)*log(mp.mpf(p)/q))/2
    return ell + pi**2/24*(3-mp.mpf(p*p+q*q+1)/(p*q)) + D(p,q)/2


def check_families():
    bound = 750
    pairs = set()
    for h in range(2, bound+1, 2):
        for sign in (-1, 1):
            c, a, b = 0, 1, h
            j = 1
            while b <= bound:
                pairs.add((a,b))
                if h <= 10 and b <= 210 and j <= 6:
                    adjust = -mp.mpf(c)/a if sign == -1 else mp.mpf((j+1)%2)/(a*b)
                    value = (log(2)**2 + C(b,-a)-C(a,b)
                             + pi**2/12*(mp.mpf(b)/a+adjust))/2
                    check("J on the two recurrences", value, direct_J(a,b))
                c, a, b = a, b, h*b+sign*a
                j += 1
    congruent = {tuple(sorted((p,q)))
                 for p in range(2,bound+1,2) for q in range(1,bound+1,2)
                 if gcd(p,q)==1 and ((p*p-1)%q==0 or (p*p+1)%q==0)
                 and (q*q-1)%(2*p)==0}
    if pairs != congruent:
        raise ArithmeticError(pairs ^ congruent)
    print(f"Congruence and recurrence lists agree through {bound} ({len(pairs)} pairs).")


def main():
    check_families()
    for q in range(1, 19):
        for p in range(1,q+1):
            if gcd(p,q)==1 and (p**4-1)%q==0 and (q**4-1)%p==0:
                if any((a*a-1)%b and (a*a+1)%b for a,b in [(p,q),(q,p)]):
                    continue
                check("F correction formula", predicted_F(p,q),
                      direct_F(p,q) - direct_F(1,1))
    def A(a,b):
        return C(b,-a)-C(a,b)+pi**2*b/(12*a)
    for a,d in [(2,4),(4,6),(6,6),(6,8)]:
        for sign in (1,-1):
            b = a*d-sign
            test = 2*log(2)**2+A(a,b)+A(d,b)
            test -= sign*Z/2*(mp.mpf(1)/a+mp.mpf(1)/d)/(1 if sign==1 else b)
            check("Two-term relations", test, 2*(direct_J(a,b)+direct_J(d,b)))
    for p,q in [(7,2),(13,5),(9,2)]:
        U,V,W,Y,P,Q=(3,0),(2,1),(1,2),(0,3),(1,-2),(2,-1)
        def bracket(z,w):
            a,c=z
            b,d=w
            return direct_J(a*p+c*q,b*p+d*q) - (direct_J(a,b) if b else 0)
        def ray(z):
            a,c=z
            return -pi**2*q/(12*a*(a*p+c*q))
        table = (direct_J(3*p,q)+direct_J(p,3*q)
                 +bracket(U,V)+bracket(V,W)+bracket(W,Y)+3*(ray(V)+ray(W))
                 +bracket(P,Y)-bracket(P,Q)-bracket(Q,U)-3*(ray(Q)+ray(U)))
        check("Index-three table", 4*direct_J(p,q), table)
    phi = (1+mp.sqrt(5))/2
    check("J(3/5)", direct_J(3,5),
          -7*pi**2/180+log(phi)**2+(log(2)**2+log(3)**2)/2-log(5)**2/4
          +mp.polylog(2,mp.mpf(1)/3)-mp.polylog(2,mp.mpf(1)/5)/2)
    check("Four integrals", direct_J(3,5)+direct_J(1,3)+direct_J(2,5)-direct_J(1,5),
          pi**2/720+5*log(2)**2/4)
    check("Index-three collected formula",
          direct_J(2,21)-direct_J(4,21)-5*direct_J(2,7),
          -3*log(2)**2-direct_J(3,4)+direct_J(2,3)+direct_J(1,6)
          +direct_J(1,2)-direct_J(6,7)-A(4,21)-A(2,7)+pi**2/126)
    for label, errors in groups.items():
        print(f"{label} ({len(errors)} cases)  max absolute error {mp.nstr(max(errors),6)}")


if __name__ == "__main__":
    main()
