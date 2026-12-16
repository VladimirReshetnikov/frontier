#!/usr/bin/env python3
"""Check the degree-minimal polynomial after a coordinate change on the lemniscate."""
from fractions import Fraction
from math import comb, factorial
import json


def multiply(a,b,n):
    out=[0]*(n+1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b[:n+1-i]):
                if y:
                    out[i+j]+=x*y
    return out


def power(a,exponent,n):
    result=[1]
    while exponent:
        if exponent%2:
            result=multiply(result,a,n)
        exponent//=2
        if exponent:
            a=multiply(a,a,n)
    return result


def check(p,N):
    q,L=p*p,p*p-1
    degree=2*q-1
    log=[Fraction(0)]*(degree+1)
    for j in range((degree-1)//4+1):
        log[4*j+1]=Fraction(comb(2*j,j),4**j*(4*j+1))
    lam=log[q]
    # Inverse of s -> s + lambda*s^q through degree 2q−1.
    sq=power(log,q,degree)
    U=[z-lam*x for z,x in zip(log,sq)]
    U[-1]+=q*lam*lam
    assert all(c.denominator%p for c in U)
    # Recover log = U + lambda U^q up to total degree 2q−1.
    assert all(a==b+lam*c for a,b,c in zip(log,U,power(U,q,degree)))
    precision=(p*N-1)//L+1
    modulus=p**precision
    units=[(x.numerator*pow(x.denominator,-1,modulus))%modulus for x in U]
    monomial=[1]
    f=[0]*(N+1)
    for _ in range(L):
        monomial=[a%modulus for a in multiply(monomial,units,N)]
        f=[(a+b)%modulus for a,b in zip(f,monomial)]
    u=(-(factorial(q)//p**(p+1))*(p*lam).numerator*pow((p*lam).denominator,-1,p))%p
    prev,cur={0:1},{1:1}
    results=[]
    for n in range(1,N+1):
        A=(p*n-1)//L
        m,r=divmod(n-1,L)
        r+=1
        expected=pow(u,m,p)*(factorial(r)//p**(r//p))%p
        value=sum(f[k]*z for k,z in cur.items())%p**(A+1)
        assert value==p**A*expected,(p,n,value//p**A,expected)
        if n<=15: results.append([n,value//p**A])
        nxt={k:(k*(k-1)*prev.get(k-2,0)-k*(k+1)*prev.get(k+2,0))%modulus
             for k in range(1,n+2) if (k-n-1)%4==0}
        prev,cur=cur,nxt
    return {'p':p,'max_order':N,'adapted_coordinate_degree_bound':degree,
            'witness_degree_in_adapted_coordinate':L,'sample_leading_digits':results}
if __name__=='__main__':
    print(json.dumps([check(3,400),check(7,240),check(11,260)],indent=2))
