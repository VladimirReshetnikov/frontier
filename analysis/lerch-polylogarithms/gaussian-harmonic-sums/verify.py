#!/usr/bin/env python3
"""Exact calculations for Gaussian harmonic sums and the Tate denominator.

Python 3.9+ standard library. No data files are read.
The motivic theorems and the Euler tail inequalities are proved in the paper.
This script implements their finite arithmetic consequences.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb as C, factorial, lcm, isqrt
import argparse


def require(p):
    if not p:
        raise ArithmeticError("certificate failed")


def vp(n, p):
    if n == 0:
        raise ValueError("zero valuation input")
    j = 0
    while n % p == 0:
        n //= p
        j += 1
    return j


def lattice(w):
    d = 2 ** (2*w + vp(factorial(w), 2))
    for p in range(3, w+2, 2):
        if all(p % k for k in range(3, isqrt(p)+1, 2)):
            m = w//(p-1)
            d *= p ** (m + vp(factorial(m), p))
    return d


def t(r, x):
    """x is the exponent of i, modulo 4."""
    x %= 4
    if r % 2 == 0:
        return Q([0, 1, 0, -1][x])
    c = Q(-1) if r == 1 else Q(1, 2**(r-1)) - 1
    return [Q(r != 1), c/2**r, c, c/2**r][x]


def cut(w, a, x=1, y=0):
    b = w-a
    def entry(r):
        return ((r == b)*t(r, y)*t(w-r, x)
                + ((-1)**b*C(r-1, b-1)*t(r, -y)
                   + (-1)**(r+a)*C(r-1, a-1)*t(r, x))*t(w-r, x+y))
    return [entry(r) for r in range(1, w)]


def solve(cols, rhs):
    n = len(rhs)
    require(len(cols) == n)
    A = [list(row) for row in zip(*cols, rhs)]
    for j in range(n):
        pivot = next(i for i in range(j, n) if A[i][j])
        A[pivot], A[j] = A[j], A[pivot]
        A[j] = [v/A[j][j] for v in A[j]]
        for i in range(n):
            if i != j and A[i][j]:
                A[i] = [u-A[i][j]*v for u,v in zip(A[i], A[j])]
    sol = [row[-1] for row in A]
    require(all(sum(c*v for c,v in zip(sol,row)) == z
                for row,z in zip(zip(*cols),rhs)))
    return sol


def system(w, b, basis):
    """T_{w-b,b} with H_n^(b). Return basis inner indices, product indices and coefficients."""
    require(w >= 3 and w % 2 == 1 and 1 <= b < w)
    m = w//2
    if basis == "odd":
        B = list(range(1,w,2))
    elif basis == "short":
        B = list(range(1,m+1))
    else:
        raise ValueError("unknown basis")
    R = list(range(1,w,2))
    cols = [cut(w,w-j) for j in B]
    cols += [[Q(k == r or k == w-r) for k in range(1,w)] for r in R]
    rhs = [2**(b-1)*(u+v) for u,v in zip(cut(w,w-b),cut(w,w-b,1,2))]
    coeff = solve(cols,rhs)
    require(coeff[m] == (-2 if b == 1 else 0))
    if basis == 'short':
        require(all(z == 0 for r,z in zip(R,coeff[m:]) if r > max(m,b)))
    if basis == 'odd' and b == 1:
        for j,z in zip(B,coeff):
            require(z.denominator % 2)
            if j == 1:
                require(vp(z.numerator,2) == 1)
            elif j == 3:
                require(vp(z.numerator,2) == 3)
            elif w % 4 == 1:
                require(vp(z.numerator,2) == 4)
            else:
                require(z.numerator % 32 == 0)
                require((z.numerator//32) % 2 == ((j == 5)+(w-3)//4) % 2)
    return B,R,coeff


# A closed interval is a pair of exact rational endpoints.
def times(z,I):
    x,y = I
    return (z*x,z*y) if z >= 0 else (z*y,z*x)


def add(I,J):
    return (I[0]+J[0],I[1]+J[1])


def mul(I,J):
    q = [x*y for x in I for y in J]
    return min(q),max(q)


@lru_cache(None)
def weights(K):
    q = 2**K
    out = []
    for n in range(K):
        q -= C(K,n)
        out.append((-1)**n*q)
    return out


@lru_cache(None)
def single(r, beta, K):
    u = sum(Q(c, ((2 if beta else 1)*n+1)**r)
            for n,c in enumerate(weights(K)))/2**K
    m = 1 if beta or r == 1 else 1-Q(1,2**(r-1))
    return u/m,(u+Q(1,2**K))/m


@lru_cache(None)
def double(a,b,v,K):
    """Imaginary part of Li_{a,b}(i,v), v = +1 or -1."""
    h = u = Q(0)
    for n,c in enumerate(weights(K)):
        if n:
            h += Q(v,(2*n-1)**b) + Q(1,(2*n)**b)
        u += c*h/(2*n+1)**a
    u /= 2**K
    err = Q(2*(K+1),3**a*2**K)
    return (u-err,u) if v == 1 else (u,u+err)


def isolate(w,b,basis,K):
    B,R,coeff = system(w,b,basis)
    d = lcm(*(z.denominator for z in coeff))
    D = lattice(w)
    I = times(2**(b-1), add(double(w-b,b,1,K),double(w-b,b,-1,K)))
    vals = [double(w-j,j,1,K) for j in B]
    vals += [mul(single(r,False,K),single(w-r,True,K)) for r in R]
    for z,V in zip(coeff,vals):
        I = add(I,times(-z,V))
    L,U = times(4,single(1,True,K))
    J = times(Q(d*D,2**(w-1)),mul(I,(1/U**w,1/L**w)))
    low = -((-J[0])//1)
    high = J[1]//1
    require(low <= high)
    if low != high:
        return None
    k = low
    q = Q(k*2**(w-1),d*D)
    margin = max(k-J[0], J[1]-k)
    bits = 0
    while margin < Q(1,2**(bits+1)):
        bits += 1
    return (B,R,coeff,d,D,k,q,bits)


FROZEN = {
    (3,1,"short"): ("-2 -2", "1/32"),
    (5,1,"short"): ("58/7 24/7 -2 0", "19/3584"),
    (7,1,"short"): ("-12334/527 -384/31 -2136/527 -2 -801/2108 0", "3179/5713920"),
    (9,1,"odd"): ("52334/37973 2824/37973 -6832/189865 -139760/265811 "
                  "-2 -290505/1063244 -201021/4252976 -78615/19442176",
                  "998183/17283022848"),
}


def run(w,b,basis,K):
    while True:
        result = isolate(w,b,basis,K)
        if result is not None:
            break
        K *= 2
    B,R,c,d,D,k,q,bits = result
    if (w,b,basis) in FROZEN:
        values,f = FROZEN[w,b,basis]
        require(c == list(map(Q,values.split())) and q == Q(f))
    print(f'T({w-b},{b})  basis={basis}  K={K}  d={d}  D={D}')
    print('  g (inner index, coefficient)  ' + '  '.join(f'({j},{z})' for j,z in zip(B,c)))
    print('  P (odd index, coefficient)    ' + '  '.join(f'({r},{z})' for r,z in zip(R,c[len(B):]) if z))
    print(f'  k={k}  max distance < 2^(-{bits})  pi^{w} coefficient={q}')


def check_products():
    """Diagnostic at the level of proper cuts, with color exponents mod 4."""
    count = 0
    for w in range(2,14):
        data = {(a,x,y):cut(w,a,x,y) for a in range(1,w)
                for x in range(4) for y in range(4)}
        for p,x,y in data:
            q = w-p
            shuffle = [Q(0)]*(w-1)
            for a in range(1,w):
                X = data[a,x,(y-x)%4]
                Y = data[a,y,(x-y)%4]
                for j in range(w-1):
                    shuffle[j] += C(a-1,p-1)*X[j] + C(a-1,q-1)*Y[j]
            stuffle = [u+v for u,v in zip(data[p,x,y],data[q,y,x])]
            target = [((r==p)+(r==q))*t(p,x)*t(q,y) for r in range(1,w)]
            require(shuffle == stuffle == target)
            count += 1
    print(f'Checked {count} projected product vectors in weights 2 through 13.')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--weight',type=int, help='an odd weight at least three')
    p.add_argument('--inner',type=int,default=1,help='harmonic index for a single weight')
    p.add_argument('--basis',choices=['odd','short','both'],default='both')
    p.add_argument('--terms',type=int,default=96,help='initial number of Euler terms')
    a = p.parse_args()
    if a.terms < 1:
        p.error("positive number of terms required")
    if a.weight is not None and (a.weight < 3 or a.weight%2 == 0 or not 1 <= a.inner < a.weight):
        p.error("require an odd weight >= 3 and 1 <= inner < weight")
    if a.weight is None:
        check_products()
    cases = ([(a.weight,a.inner)] if a.weight is not None else
             [(w,1) for w in range(3,18,2)] + [(5,2),(5,3),(7,2),(7,3),(9,3),(11,5)])
    for w,b in cases:
        for basis in (['odd','short'] if a.basis=='both' else [a.basis]):
            run(w,b,basis,a.terms)
    print('All requested intervals isolate a single integer.')
