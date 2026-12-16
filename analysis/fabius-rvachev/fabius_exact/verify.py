"""Exact checks and a small evaluator for Exact Fabius values and their q-analogs.
Python 3.10+ standard library. Run without -O to keep the assertions.
Coefficients of all polynomials are stored in increasing degree order.
"""
from fractions import Fraction as F
from functools import cache
from math import comb as C, factorial as fac, prod, gcd, lcm, isqrt
from itertools import combinations
from sys import argv


def eps(i):
    return (-1)**i.bit_count()


def pairs(n):
    return n*(n-1)//2


def v(a):
    if not a:
        return float('inf')
    def val(t):
        return (t & -t).bit_length()-1
    return val(a.numerator)-val(a.denominator)


def mod(x, l):
    p = 1 << l
    return x.numerator*pow(x.denominator, -1, p) % p


@cache
def mu(n):
    if not n:
        return F(1)
    return sum(C(n,j)*mu(j)/(n-j+1) for j in range(n))/(2**n-1)


@cache
def bern(n):
    if not n:
        return F(1)
    return -sum(C(n+1,j)*bern(j) for j in range(n))/(n+1)


@cache
def W(n):
    return sum(C(n,j)*mu(j)*bern(n-j) for j in range(n+1))


def power(n, x):
    return sum(C(n,j)*x**(n-j)*mu(j) for j in range(n+1))


def dyadic(n, m):
    """F(m/2**n), on the CDF branch, using symmetry at the upper end."""
    if m <= 0: return F(0)
    if m >= 2**n: return F(1)
    if 2*m > 2**n: return 1-dyadic(n, 2**n-m)
    return sum(eps(k)*power(n,m-k-1) for k in range(m))/(fac(n)*2**pairs(n))


def jet(n, m, j):
    if j == 0: return dyadic(n, m)
    if j > n: return F(0)
    a, b = divmod(m, 2**(n-j+1))
    return eps(a)*2**pairs(j+1)*dyadic(n-j, min(b,2**(n-j+1)-b))


def approx(x, n):
    """A rational center and rigorous absolute error for rational 0<=x<=1."""
    x = F(x)
    assert 0 <= x <= 1 and n >= 0
    m = round(x*2**n)
    delta = x-F(m, 2**n)
    return (sum(jet(n,m,j)*delta**j/fac(j) for j in range(n+1)),
            F(1, 2**pairs(n+1)*fac(n+1)))


def add(A, B):
    R = [F(0)]*max(len(A), len(B))
    for i,x in enumerate(A): R[i] += x
    for i,x in enumerate(B): R[i] += x
    return R


def scale(A, c):
    return [a*c for a in A]


def mult(A, B):
    R = [F(0)]*(len(A)+len(B)-1)
    for i,x in enumerate(A):
        for j,y in enumerate(B):
            R[i+j] += x*y
    return R


def at(A, x):
    out = F(0)
    for a in reversed(A): out = x*out+a
    return out


@cache
def poly(n, delta):
    if not n: return [F(1)]
    A, tail = [], [F(1)]
    for k in reversed(range(n)):
        term = mult(poly(k,delta), tail)
        A = add(A, [0]*k+scale(term, F(1, fac(delta*(n-k)+1))))
        if k: tail = add(tail, [0]*k+scale(tail, -1))
    while len(A)>1 and A[-1]==0: A.pop()
    return A


def todd(n, delta):
    d = prod(p**(n//(p-1)) for p in range(2,n+2)
             if all(p%k for k in range(2,isqrt(p)+1)))
    return d if delta == 1 else d//2**n.bit_count()


def centered(m):
    return at(poly(m,2)[::-1],4)*fac(2*m)/prod(4**i-1 for i in range(1,m+1))


def divisors(n):
    return [d for d in range(1,n+1) if n%d==0]


def check_congruences(m,K):
    # [m]_Q!, with and without the factor 1+Q
    short = [F(1)]
    for j in range(3,m+1):
        short = mult(short,[F(1)]*j)
    gauss = [F(1)] if m<2 else mult(short,[1,1])
    assert all(v(x-y)>=1 for x,y in zip(K,gauss,strict=True))
    if m<2: return
    D = F(todd(2*m,2),fac(2*m))
    a = D*prod(range(1,2*m,2))/3**m
    b = D*2*C(2*m,4)*prod(range(1,2*m-4,2))/(15*3**(m-2))
    rhs = add(scale(gauss,a),scale(mult(short,[1,-1]),b))
    assert all(v(x-y)>=2 for x,y in zip(K,rhs,strict=True))


def q_sample(q,m):
    """Exact F_q(q**(2*m)/2) for q<=2/3. For larger q this is U_m."""
    return q**pairs(2*m+1)*at(poly(m,2),q*q)/(2**(2*m+1)*prod(1-q**(2*i) for i in range(1,m+1)))


@cache
def q_moment(q,n):
    if n==0: return F(1)
    return sum(C(n,j)*q**j*(1-q)**(n-j)*q_moment(q,j)/(n-j+1)
               for j in range(n))/(1-q**n)


def check_samples():
    for m in range(13):
        odd = 2*m+1
        assert q_sample(F(1,2),m)==dyadic(odd,1)
        even = sum(bern(2*j)*centered(m-j)/(fac(2*j)*fac(2*(m-j))) for j in range(m+1))
        assert even/2**pairs(2*m)==dyadic(2*m,1)
        for q in [F(1,3),F(3,5),F(2,3),F(3,4),F(4,5)]:
            central = sum(C(2*m,j)*(-2)**j*q_moment(q,j) for j in range(2*m+1))
            head = q**pairs(odd)*central/(2**odd*fac(2*m)*(1-q)**(2*m))
            assert head==q_sample(q,m)
    print('Single-polynomial samples, simplex bounds and even companions through m=12 passed.')
    print('Critical sample F_(2/3)(8/81) =',q_sample(F(2,3),2))
    # At q=4/5 and m=1, bound the true CDF by truncating after 13 uniforms.
    q=F(4,5)
    L=13
    t=q*q/2
    weights=[(1-q)*q**i for i in range(L)]
    sums=[(F(0),1)]
    for y in weights:
        sums += [(x+y,-s) for x,s in sums if x+y<t]
    def cdf(b):
        return sum(s*max(b-x,F(0))**L for x,s in sums)/(fac(L)*prod(weights))
    lo,hi=cdf(t-q**L),cdf(t)
    # For the two cap losses, d_1+d_2>1/2, so there is no intersection.
    # E[(b-prefix)_+^2] is a clipped simplex moment of degree L+2.
    def G(b):
        return 2*sum(s*max(b-x,F(0))**(L+2) for x,s in sums)/(fac(L+2)*prod(weights))
    cuts=[F(1,2)-(1-q)/q**j for j in (1,2)]
    assert 0<max(cuts)<t and sum(cuts)<F(1,2)
    upper = q_sample(q,1)
    scale_factor=q**3/(2*(1-q)**2)
    cap_lo=upper-scale_factor*sum(G(y) for y in cuts)
    cap_hi=upper-scale_factor*sum(G(y-q**L) for y in cuts)
    assert lo<cap_lo<cap_hi<hi and F(295716,10**7)<cap_lo<cap_hi<F(296268,10**7)<upper
    assert q_sample(F(2,3),2)==F(44,2132325)
    print('Overlapping sample F_(4/5)(8/25), exact cap interval shown as floats',
          float(cap_lo),float(cap_hi),'upper expression',upper)


def check_polynomials():
    for delta,top in [(1,20),(2,16)]:
        for i in range(top+1):
            A = poly(i,delta)
            d = todd(i*delta,delta)
            assert lcm(*(a.denominator for a in A)) == d
            assert gcd(*(int(a*d) for a in A))==1
            if delta==1:
                assert at(A,1)==F(1,2**i)
                assert at(A,F(1,2))*fac(i)/prod(2-F(1,2**j) for j in range(i))==mu(i)
                continue
            assert len(A)==1+pairs(i) and min(A)>0 and at(A,1)==F(1,6**i)
            assert centered(i)==2*mu(2*i+1)/(2*i+1)
            if not i: continue
            K = scale(A[::-1],d)
            check_congruences(i,K)
            orbits = {}
            for k in divisors(i):
                a = i//k
                zeta = (-1)**(a-1)*2**(2*a-1)*bern(2*a)/fac(2*a)
                fixed = d*zeta**k
                count = (fixed-sum(j*m for j,m in orbits.items() if k%j==0))/k
                assert count.denominator==1 and count>0
                orbits[k] = int(count)
            for j in range(i):
                assert sum(K[j::i]) == sum(u for k,u in orbits.items() if j%(i//k)==0)
            if i<=6:
                print('K', i, list(map(int,K)), 'cycles',orbits)
    for n in range(33):
        assert mu(n)==sum(C(n,2*j)*centered(j) for j in range(n//2+1))/2**n
    print('Primitive scalar denominators and moments through N=20 and m=16 passed.')


@cache
def mixed(a,b):
    if not a+b: return F(1)
    return sum(C(a,u)*C(b,w)*fac(u)*fac(w)*mixed(a-u,b-w)/fac(u+w+1)
               for u in range(a+1) for w in range(b+1) if u+w)/(2**(a+b)-1)


@cache
def desc(n,j):
    if not n: return [F(1)]
    D = [F(0)]*(n+1)
    for k in range(n):
        D = add(D, [0]*(k<j)+desc(n-1,k))
    return D


def grid(n):
    H = [F(0)]*(n+1)
    for j in range(n+1):
        H = add(H,scale(desc(n,j),C(n,j)*mixed(j,n-j)/fac(n)))
    assert H==H[::-1] and sum(H)==1
    assert lcm(*(a.denominator for a in H))==lcm(*((power(n,j)/fac(n)).denominator for j in range(n+1)))
    A = H
    for j in range(n):
        A = mult(A,[F(1,2**j)]*(2**j))
    R = [F(0)]
    for x in A: R.append(R[-1]+x)
    assert lcm(*(a.denominator for a in R))==2**pairs(n)*lcm(*(a.denominator for a in H))
    return R


def weight(n,h):
    return 1+pairs(h)+v(fac(n)//fac(n-h))


def col(n,m):
    def H(y):
        return sum(C(n,j)*2**j*W(j)*y**(n-j) for j in range(0,n+1,2))
    return eps(m//2)*(H(m)+sum((eps(i)-eps(i-1))*H(m-2*i) for i in range(1,m//2+1)))


def check_midpoints():
    def interp(h,q,values):
        return sum(values[i]*prod(-q**j/(q**i-q**j) for j in range(h+1) if i!=j)
                   for i in range(h+1))
    for n in range(7):
        for m in [0,1,2,3,5,2**n,2**n+3,2**(n+1)+1]:
            target=sum(eps(j)*dyadic(n,m-j*2**n) for j in range((m>>n)+1))
            terms=[]
            for i in range(n+1):
                d=n+i
                A=sum(eps(l)*(2*(2**i*m-l)-1)**d for l in range(m*2**i))
                terms.append(F(A,fac(d)*2**pairs(d+1)))
            assert interp(n,F(1,2),terms)==interp(n//2,F(1,4),terms)==target
    print('Midpoint interpolation on both grids, including the signed extension, passed.')


def check_grids():
    total = 0
    for n in range(1,10):
        G = grid(n)
        assert G[1] == mu(n)/(fac(n)*2**pairs(n))
        A = [power(n,j) for j in range(2**n)]
        for m,x in enumerate(G):
            assert x*fac(n)*2**pairs(n)==sum(eps(k)*A[m-1-k] for k in range(m))
        R = {m:eps(m//2)*G[m]*fac(n)*2**(pairs(n)+1) for m in range(1,2**n,2)}
        for m,t in R.items():
            assert v(t)==0
            if n<=7: assert t-2**n*W(n)==col(n,m)
        for i,j in combinations(R,2):
            h = v(j-i)
            if n%2==0 and h==1: h = v(j+i)
            assert v(R[i]-R[j])==weight(n,h)
            total += 1
        I = range(1,n) if n%2 else range(2,n+1)
        for l in range(1,2+pairs(n)+v(fac(n))):
            assert len({mod(t,l) for t in R.values()})==2**sum(weight(n,h)<l for h in I)
        print('row',n, 'edge',G[1], 'common denominator', lcm(*(x.denominator for x in G)))
        if n==4: print('mod 256', [mod(t,8) for t in R.values()])
    assert dyadic(3,3)==F(73,288)
    print('Positive grids, simplex, signed distances and residue counts passed.',total,'pairs.')


def check_columns():
    for n in range(1,65):
        assert v(mu(n))==-1 and (W(n)==0 if n%2 else v(W(n))==-1)
    for m in [1,3,5,7,13,19]:
        levels = range(m.bit_length(),41)
        T = {n:col(n,m) for n in levels}
        for n in levels:
            assert T[n]+2**n*W(n)==eps(m//2)*dyadic(n,m)*fac(n)*2**(pairs(n)+1)
        for a,b in combinations(levels,2):
            if (a-b)%2==0: assert v(T[a]-T[b])==v(a-b)
    print('Six corrected columns through level 40 passed.')
    for x in [F(1,3),F(1,5),F(2,7)]:
        a,b=approx(x,8)
        c,d=approx(x,11)
        assert abs(a-c)<=b+d
        print('F('+str(x)+') within',d,'of',c)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Checks need assertions enabled')
    if len(argv)==3:
        print(dyadic(*map(int,argv[1:])))
    else:
        check_polynomials()
        check_samples()
        check_midpoints()
        check_grids()
        check_columns()
