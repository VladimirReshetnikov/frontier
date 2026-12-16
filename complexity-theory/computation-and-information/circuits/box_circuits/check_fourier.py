#!/usr/bin/env python3
"""Check the elementary four-coordinate Fourier construction in Section 3.

Elements of small finite fields are encoded by base-p coefficient digits.
Only exact finite identities are checked, not Fourier circuit complexity.
"""
from itertools import product

def check(p,modulus,l):
    # Modulus is monic, low-order coefficient first.
    d=len(modulus)-1
    q=p**d
    def digits(a):
        return [(a//(p**i))%p for i in range(d)]
    def pack(a):
        return sum(x%p*p**j for j,x in enumerate(a))
    def add(a,b):
        return pack([x+y for x,y in zip(digits(a),digits(b))])
    def neg(a):
        return pack([-x for x in digits(a)])
    def mul(a,b):
        c=[0]*(2*d-1)
        for i,x in enumerate(digits(a)):
            for j,y in enumerate(digits(b)):
                c[i+j]+=x*y
        for i in range(2*d-2,d-1,-1):
            for k,w in enumerate(modulus):
                c[i-d+k]-=c[i]*w
        return pack(c[:d])
    plus=[[add(a,b) for b in range(q)] for a in range(q)]
    mult=[[mul(a,b) for b in range(q)] for a in range(q)]
    def total(xs):
        t=0
        for x in xs:
            t=plus[t][x]
        return t
    def prod(*xs):
        t=1
        for x in xs:
            t=mult[t][x]
        return t
    def inv(a):
        assert a and 1 in mult[a]
        return mult[a].index(1)
    assert all(prod(a,inv(a))==1 for a in range(1,q))
    def power(a,k):
        return prod(*([a]*k))
    omega=next(a for a in range(1,q) if power(a,l)==1 and
               all(power(a,k)!=1 for k in range(1,l)))
    def mm(a,b):
        return [[total(mult[x][y] for x,y in zip(row,col))
                 for col in zip(*b)] for row in a]
    def word(*args):
        a=args[0]
        for b in args[1:]:
            a=mm(a,b)
        return a
    def diag(z):
        return [[x if i==j else 0 for j in range(len(z))] for i,x in enumerate(z)]
    def scale(i,c):
        return diag([c if i==j else 1 for j in range(l)])
    def scale_inverse(i,c):
        return scale(i,inv(c))
    eye=diag([1]*l)
    f=[[power(omega,(i*j)%l) for j in range(l)] for i in range(l)]
    fi=[[prod(inv(l%p),power(omega,(-i*j)%l)) for j in range(l)] for i in range(l)]
    assert mm(f,fi)==eye
    count=0
    for t in range(q):
        z=([1,t,neg(plus[1][t])] if l==3 else [1,1,t,neg(plus[2][t])])
        if not all(z) or not total(inv(x) for x in z):
            continue
        assert not total(z)
        g=word(f,diag(z),fi)
        gi=word(f,diag([inv(x) for x in z]),fi)
        assert mm(g,gi)==eye and not g[0][0] and gi[0][0]
        i=next(j for j in range(1,l) if g[j][0])
        for a,b in product(range(2,min(q,6)),repeat=2):
            m=word(g,scale(0,b),gi)
            mi=word(g,scale_inverse(0,b),gi)
            assert mm(m,mi)==eye
            r=word(scale(0,a),m,scale_inverse(0,a),mi)
            ri=word(m,scale(0,a),mi,scale_inverse(0,a))
            assert mm(r,ri)==eye
            h=word(scale(i,a),r,scale_inverse(i,a),ri)
            v=h[i][0]
            assert v
            h[i][0]=0
            assert h==eye
            count+=1
    assert count
    print(f"PASS  order {l} Fourier matrix over F_{q} with {count} parameter choices")
    return count

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O to keep the checks enabled.')
    total=check(2,[1,1,0,0,1],3)+check(3,[1,0,1],4)+check(5,[2,0,1],3)
    print("Total isolated binary additions checked:",total)
