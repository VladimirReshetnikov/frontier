"""Exact high-valuation example and elementary coefficient checks."""
from fractions import Fraction as F
H=(549806430204864490157810211181640625,432181202257616392838287353515625,
   497577733884372638735595703125,28321090578679361484375000,
   85585228375218750,5321761711875)
one=(1,0,0,0,0,0)
x=(0,1,0,0,0,0)

def mul(a,b,m):
    z=[0]*11
    for i,p in enumerate(a):
        for j,q in enumerate(b):z[i+j]=(z[i+j]+p*q)%m
    for i in range(10,5,-1):
        for j,h in enumerate(H):z[i-6+j]=(z[i-6+j]-z[i]*h)%m
    return tuple(z[:6])

def powx(e,m):
    a=x;r=one
    while e:
        if e&1:r=mul(r,a,m)
        a=mul(a,a,m);e>>=1
    return r

def val(n):
    assert n
    return (n&-n).bit_length()-1

if __name__=='__main__':
    q=0
    D0=list(powx(63,2**12));D0[0]-=1
    assert all(z%16==0 for z in D0)
    D=tuple((z//16)%256 for z in D0)
    assert powx(12,256)[5]==80 and mul(powx(12,256),D,256)[5]==39
    for k in range(64):
        m=2**(k+5)
        q+=2**k*bool(powx(12+63*q,m)[5])
        assert not powx(12+63*q,m)[5]
    e=12+63*q
    z=powx(e,2**84)[5]
    assert (q,e,val(z))==(7895094859688600013,497390976160381800831,70)
    print('q modulo 2^64, exponent, exact valuation:',q,e,val(z))
    # Reduced triples: positive a, |b|<=a<=c; choose b>=0 on a boundary.
    forms=[]
    for a in range(1,6):
        for b in range(-a,a+1):
            if (b*b+87)%(4*a):continue
            c=(b*b+87)//(4*a)
            if c<a or ((abs(b)==a or a==c) and b<0):continue
            forms.append((a,b,c))
    assert len(forms)==6 and sum(a==1 for a,b,c in forms)==1
    assert (1-F(1,10))**-5-1<1
    print('Reduced forms:',forms)
    for m in range(1,7):
        v=[min(3*(h-j)+h.bit_count()-j.bit_count() for h in range(m,20)) for j in range(m)]
        print('Block',m,'precisions:',v)
        assert all(3*(20-j)-1>v[j] for j in range(m))
