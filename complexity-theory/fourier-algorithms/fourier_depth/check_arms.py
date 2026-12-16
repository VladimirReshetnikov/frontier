#!/usr/bin/env python3
"""Finite checks for directed routing. Python 3.9+, standard library only.

Column convention: |x,y,u> is sent to |x + L u, y, u + v y>.
Take K^a to add a*y to x. The orientation g(w,v)=+1/B on a
nonzero off-diagonal R[w,v] then produces a(1-h/B) on directed words.
Changing the sign of the shear requires changing the arm sign as well.
All checks are finite. No asymptotic assertion is tested here.
"""
from fractions import Fraction
from itertools import product
from math import comb
from random import Random


class Field:
    """F4 = F2[z]/(z^2+z+1), F9 = F3[z]/(z^2+1), or a prime field.
    The pair a+b*z is represented by a+p*b. Tables keep small sums exact.
    """
    def __init__(self, p, quadratic):
        self.p = p
        self.n = n = p*p if quadratic else p
        self.add = [[(a%p+b%p)%p + p*((a//p+b//p)%p)
                     for b in range(n)] for a in range(n)]
        def multiply(a, b):
            u,x = divmod(a,p)
            v,y = divmod(b,p)
            return (x*y-u*v)%p + p*((x*v+y*u-int(p==2)*u*v)%p)
        self.mul = [[multiply(a,b) for b in range(n)] for a in range(n)]

    def roots(self, order):
        for a in range(1,self.n):
            values = [1]
            for _ in range(order):
                values.append(self.mul[values[-1]][a])
            if values[-1] == 1 and len(set(values[:-1])) == order:
                return values[:-1]
        raise AssertionError("Root does not exist")


def dot(u,v):
    assert len(u) == len(v)
    return sum(x*y for x,y in zip(u,v))


def minus(u,v,l):
    assert len(u) == len(v)
    return tuple((x-y)%l for x,y in zip(u,v))


def unit(i,n):
    return tuple(int(i==j) for j in range(n))


def power_shifts(n):
    return [tuple(0 for _ in range(n))] + [unit(i,n) for i in range(n)]


def radial(l,p,L):
    """p(h) in prime subfield and coefficients of binom(L-h,j)."""
    if l==3:
        assert p==2
        B=(L+1)//2
        assert L==2*B-1 and (B&(B-1))==0 and B%3!=0
        vals=[comb(L-h,B-1)%p for h in range(L+1)]
        assert [h for h,z in enumerate(vals) if z]==[0,B]
        d=B-1
    else:
        assert l==2 and p!=2
        B=1
        d=L//2
        vals=[]
        for h in range(L+1):
            f=Fraction(1)
            for i in range(1,d+1):
                f*=Fraction(2*i-h,2*i)
            # Cancel first. Individual i can be divisible by p.
            assert f.denominator%p
            vals.append(f.numerator*pow(f.denominator,-1,p)%p)
    co=[]
    for j,z in enumerate(reversed(vals)):
        co.append((z-sum(co[k]*comb(j,k) for k in range(j)))%p)
    assert not any(co[d+1:])
    assert vals[0]==1
    assert all(h%l==B%l for h in range(1,L+1) if vals[h])
    for h in range(L+1):
        assert vals[h]==sum(co[j]*comb(L-h,j) for j in range(d+1))%p
    return vals,co[:d+1],B


def directed_alphabet(l,p,t,b,B):
    letters=list(product(range(t),repeat=b))
    c=pow(B,-1,l)
    def element(w,v):
        shifts=minus(w,v,t)
        return (-1)**sum(shifts)%p if max(shifts)<=1 else 0
    R=[[element(w,v) for v in letters] for w in letters]
    q=len(R)
    g=[[0]*q for _ in range(q)]
    for i in range(q):
        assert R[i][i]==1
        for j in range(q):
            if i!=j and R[i][j]:
                assert not R[j][i]
                g[i][j],g[j][i]=c,(-c)%l
    return R,g


def spectrum(f,l,t,b,L):
    """DFT of the masked radial matrix's first column by digit passes.
    A frequency letter belongs to S exactly when none of its b digits is 0.
    """
    vals,co,B=radial(l,f.p,L)
    R,_=directed_alphabet(l,f.p,t,b,B)
    q=t**b
    a=[]
    for w in product(range(q),repeat=L):
        value=vals[sum(j!=0 for j in w)]
        for j in w:
            value=value*R[j][0]%f.p
        a.append(value)
    roots=f.roots(t)
    for r in range(L*b):
        stride=t**r
        for start in range(0,len(a),stride*t):
            for base in range(start,start+stride):
                x=a[base:base+t*stride:stride]
                for k in range(t):
                    total=0
                    for i,z in enumerate(x):
                        total=f.add[total][f.mul[z][roots[(i*k)%t]]]
                    a[base+k*stride]=total
    count=0
    for freq,value in zip(product(range(t),repeat=L*b),a):
        if value:
            defects=sum(0 in freq[j*b:(j+1)*b] for j in range(L))
            assert defects<len(co)
            count+=1
    assert count
    return count,len(a)


def arms(l,a,g,v,w,x,y,u):
    """Use the physical arm permutations, without simplifying their product."""
    q=len(g)
    L=len(v)
    assert len(w)==L and len(u)==L*q
    Lv=tuple(a*z%l for d in v for z in g[d])
    Lw=tuple(a*z%l for d in w for z in g[d])
    vv=tuple(z for d in v for z in unit(d,q))
    vw=tuple(z for d in w for z in unit(d,q))
    b=minus(Lv,Lw,l)
    c=minus(vv,vw,l)
    assert dot(Lv,vv)%l==dot(Lw,vw)%l==dot(b,c)%l==0
    # T_v, then K^a, then T_w^{-1}.
    xu=(x+dot(Lv,u))%l
    uu=tuple((r+y*s)%l for r,s in zip(u,vv))
    xu=(xu+a*y)%l
    xu=(xu-dot(Lw,uu))%l
    uu=tuple((r-y*s)%l for r,s in zip(uu,vw))
    central=a*(1-sum(g[i][j] for i,j in zip(w,v)))%l
    assert xu==(x+dot(b,u)+central*y)%l
    assert uu==tuple((r+y*s)%l for r,s in zip(u,c))
    return b,c,central


def chart(f,l):
    """For every offset s=Delta L.u0, check the complete two-axis matrix.
    Write u=u0+r*Delta v. If central=0, partial spectral action on (x,y,r)
    sends (x,y,r) to (x+s,y,r+y). Fourier conversion of the r-line and
    inverse conversion of y must give the monomial (x,z,h)->(x+s,z+h,h).
    """
    roots=f.roots(l)
    invsq=pow(l*l,-1,f.p)
    for s,x,z,h in product(range(l),repeat=4):
        out={}
        for y,r in product(range(l),repeat=2):
            # H_y and H_H^(-1) on input.
            vin=roots[(y*z-r*h)%l]
            xx,rr=(x+s)%l,(r+y)%l
            for zz,hh in product(range(l),repeat=2):
                vout=roots[(rr*hh-y*zz)%l]
                idx=xx,zz,hh
                out[idx]=f.add[out.get(idx,0)][f.mul[vin][vout]]
        clean={k:f.mul[invsq][v] for k,v in out.items() if v}
        assert clean=={((x+s)%l,(z+h)%l,h):1}


def check_arms(f,l,b,L):
    t=4 if f.p==3 else 3
    vals,co,B=radial(l,f.p,L)
    R,g=directed_alphabet(l,f.p,t,b,B)
    q=len(R)
    for a,i,j in product(range(1,l),range(q),range(q)):
        for u in power_shifts(q):
            _,c,h=arms(l,a,g,[i],[j],1,1,u)
            if i==j:
                assert not any(c) and h==a
    # Translation invariance reduces all support patterns to v=0.
    src=(0,)*L
    rng=Random(1206)
    count=0
    for w in product([i for i in range(q) if R[i][0]],repeat=L):
        dist=sum(i!=0 for i in w)
        weight=vals[dist]
        for i in w:
            weight=weight*R[i][0]%f.p
        if not weight:
            continue
        count+=1
        u=tuple(rng.randrange(l) for _ in range(q*L))
        for a in range(1,l):
            bvec,cvec,h=arms(l,a,g,src,w,1,1,u)
            if not dist:
                assert h==a and not any(cvec) and not any(bvec)
            else:
                assert h==0 and any(cvec)
        # Local cancellation of identity minus its correction.
        correction=0 if dist==0 else -weight
        assert (weight+correction)%f.p==int(w==src)
    chart(f,l)
    nz,n=spectrum(f,l,t,b,L)
    print(f"F{f.n}, radix {l}, alphabet {t}^{b}, length {L}: "
          f"{count} supported differences, {nz}/{n} Fourier support, arms and chart passed")


def tag(tags,j,left,p):
    """Return coefficient and altered bit string. In odd characteristic
    use the Jordan-Wigner signed flip in both sums."""
    bit=1<<j
    if p==2:
        if bool(tags&bit)!=left:
            return 0,tags
        s=1
    else:
        s=(-1)**bin(tags&(bit-1)).count("1")%p
    return s,tags^bit


def match(p,m):
    """Compute the two products in the tag commutator or anticommutator.
    Data actions commute and are recorded as formal symbols indexed by
    the ordered pair (i,j), including cross terms.
    """
    for t in range(1<<m):
        out={}
        for i,j in product(range(m),repeat=2):
            for rev in [False,True]:
                a,b=t,1
                for left in (rev,not rev):
                    c,a=tag(a,i if left else j,left,p)
                    b=b*c%p
                key=(i,j,a)
                out[key]=(out.get(key,0)+(-1 if rev and p==2 else 1)*b)%p
        out={k:v for k,v in out.items() if v}
        assert out=={(i,i,t):2%p if p!=2 else 1 for i in range(m)}


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    for p in [2,3,7]:
        match(p,6)
    print("Six-index matching passed over F2, F3 and F7")
    for n in (3,7,15,31,63):
        radial(3,2,n)
        for p in (3,5,7):
            radial(2,p,n)
    check_arms(Field(2,True),3,2,3)
    check_arms(Field(3,True),2,2,3)
    check_arms(Field(7,False),2,2,3)
    check_arms(Field(2,True),3,1,7)
    check_arms(Field(3,True),2,1,7)
    print("PASS")
