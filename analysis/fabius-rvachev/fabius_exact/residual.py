"""A finite-field nonvanishing certificate for the raw moment conjecture.
Usage: python residual.py 512 > residual.csv
No dependencies. Each row checks all 0 <= r < lcm(2,d) at once.
"""
from math import isqrt, gcd
from sys import argv
from operator import mul

def prime(p):
    return p>=2 and all(p%a for a in range(2,isqrt(p)+1))

def factors(d):
    i=2
    while i*i<=d:
        if d%i==0:
            yield i
            while d%i==0: d//=i
        i+=1
    if d>1:yield d

def roots(d,p):
    divs=list(factors(d))
    for a in range(2,p):
        x=pow(a,(p-1)//d,p)
        if all(pow(x,d//k,p)!=1 for k in divs):
            assert pow(x,d,p)==1
            yield x
            return

def check(d,p,x):
    L=2*d//gcd(2,d)
    assert p>L+1 and (p-1)%d==0 and prime(p)
    assert pow(x,d,p)==1 and all(pow(x,d//k,p)!=1 for k in factors(d))
    # c_j = j [t^j] log((exp(t)-1)/t) by division of power series.
    g=[1]
    for j in range(1,L):g.append(g[-1]*pow(j+1,-1,p)%p)
    c=[0]
    for j in range(1,L):
        val=(j*g[j]-sum(map(mul,c[1:],g[j-1:0:-1])))%p
        c.append(val)
        if j>1 and j%2: assert val==0
    # a_j is the coefficient of the normalized uncentered MGF.
    b=[0,(p+1)//2]
    for j in range(2,L):
        b.append(0 if j%2 else c[j]*pow(1-x,j,p)*pow(1-pow(x,j,p),-1,p)%p)
    a=[1];product=1
    for j in range(1,L):
        value=(sum(map(mul,b[1:j+1],a[::-1]))*pow(j,-1,p))%p
        if not value:return 0
        a.append(value)
        product=product*value%p
    return product

def row(d):
    L=2*d//gcd(2,d)
    for k in range(max(8,2*L//d),100000):
        p=k*d+1
        if not prime(p):continue
        x=next(roots(d,p))
        cert=check(d,p,x)
        if cert:
            return d,L,p,x,cert
    raise RuntimeError(('no witness',d))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Checks need assertions enabled')
    if len(argv)>1 and argv[1]=='--verify':
        import csv
        from pathlib import Path
        with Path(__file__).with_name('residual.csv').open() as file:
            data=list(csv.DictReader(file))
        assert len(data)==511
        for i,record in enumerate(data,2):
            d,L,p,x,c=map(int,record.values())
            assert i==d and L==2*d//gcd(2,d) and check(d,p,x)==c!=0
        print('Verified orders 2 through',len(data)+1)
    else:
        stop=int(argv[1]) if len(argv)>1 else 40
        print('d,L,prime,root,product')
        for d in range(2,stop+1):print(*row(d),sep=',',flush=True)
