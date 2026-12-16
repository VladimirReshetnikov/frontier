#!/usr/bin/env python3
"""Second replay of the multivariable inequalities. Does not import verify.py.
Adapted from the audit in the supplied Weighted Corners manuscript.
Algebra uses raw Laplacian minors and Laurent expansion of L.
The scalar checks remain in verify.py.
"""
from collections import Counter
from fractions import Fraction as Rat
from itertools import permutations, product
from math import factorial, isqrt, lcm
from pathlib import Path
from multiprocessing import Pool
from functools import lru_cache
import gzip, json, sys
if not __debug__:
    raise SystemExit("Enable assertions.")

S=10**10
H=10**24
J=86400
D=lcm(64*10**6,11664,3600*S*J)
assert 3**8*8**61*H < factorial(61)

def exponential(z):
    # Argument in units of 1/(S J). Signed Horner evaluation.
    assert abs(z)<=8*S*J
    y=H
    for b in range(60,0,-1):
        y=H+(y*z)//(b*S*J)
    return y

# Integer linear forms on the 15 data coordinates.
def add(*a): return tuple(map(sum,zip(*a)))
def scale(n,a):
    v=tuple(int(n*z) for z in a)
    assert all(n*z==w for z,w in zip(a,v))
    return v
def minus(a): return tuple(-z for z in a)
basis=[tuple(J*int(i==j) for j in range(15)) for i in range(15)]
one=(0,)*15
V=range(4)
mean=scale(Rat(1,12),add(*basis[:12]))
edges=list(permutations(V,2))
X={e:add(basis[k],minus(mean)) for k,e in enumerate(edges)}
Y=scale(Rat(1,10),basis[12])
A={e:add(X[e],Y) for e in edges}

def laplacian():
    # Columns 0,1,2 minus column 3, rows 0,1,2.
    def entry(i,j):
        if i!=j: return [(-1,minus(A[i,j]))]
        return [(1,minus(A[a,j])) for a in V if a!=j]
    def reduced(i,j):
        return entry(i,j)+[(-t,f) for t,f in entry(i,3)]
    ans=Counter()
    for i,j,k in permutations(range(3)):
        sign=(j-i)*(k-i)*(k-j)//2
        for (a,u),(b,v),(d,w) in product(reduced(0,i),reduced(1,j),reduced(2,k)):
            ans[add(u,v,w)]+=sign*a*b*d
    terms=[a for a,b in ans.items() if b]
    assert len(terms)==64 and sum(ans.values())==64 and min(ans.values())>=0
    return terms

forest=laplacian()
def triangles(i,table):
    a,b,c=sorted(set(V)-{i})
    return [add(table[a,b],table[b,c],table[c,a]),add(table[b,a],table[c,b],table[a,c])]
cycles=[triangles(i,A) for i in V]
u0,u1=[scale(Rat(1,2),add(*triangles(i,X))) for i in (0,1)]
def formula(case):
    _,_,k,b,p,chi,zeta,cap=case
    z=minus(scale(Rat(k,4),Y))
    if p==1:
        z=add(z,basis[14],scale(Rat(chi,100),add(X[0,1],minus(X[1,0]))),
              scale(Rat(3,10),add(X[2,0],X[3,0],minus(X[2,1]),minus(X[3,1]))),
              scale(Rat(-1,6),add(u0,u1)))
    else:
        z=add(z,scale(Rat(-1,3),u0),minus(u1))
    # Expand A10 A20 (L01 - b exp(z) L02) from its definition.
    terms=Counter()
    for j,f,c in [(1,one,10**6),(2,z,-b)]:
        base=add(X[1,0],X[2,0],minus(X[j,0]),f)
        for h in (1,2,3):
            terms[add(base,minus(X[h,0]))]+=2*c
            terms[add(base,minus(X[0,j]),X[0,h],minus(X[h,0]))]-=c
        terms[add(base,minus(X[0,j]))]+=c
    # File order of negatives, identified by their monomials.
    other=[add(X[0,2],minus(X[0,1])),
           add(X[0,3],X[2,0],minus(X[0,1]),minus(X[3,0])),
           add(z,X[1,0],minus(X[2,0])),
           add(z,X[1,0],minus(X[3,0])),
           add(z,X[1,0],minus(X[0,2])),z]
    assert len(set(other))==6 and {a for a in terms if terms[a]<0}==set(other)
    center=scale(Rat(-1,6),add(*other))
    positive=[(add(f,center),v*(D//10**6)) for f,v in terms.items() if v>0]
    return positive,[add(f,center) for f in other],[-(D//10**6)*terms[f] for f in other]

@lru_cache(maxsize=20000)
def upper(x): return exponential(x*J)+6600

def audit(record):
    case=record['case']
    i,j,k,b,p,chi,zeta,cap=case
    assert all(type(z)==int for z in case) and p in (1,4) and 0<=i<j<=980
    assert 0<=zeta<=400 and 0<cap<=900 and k>=0 and b>0
    quad=[]
    if p==1:
        for d in (1,2,3):
            e,f=sorted(set(V)-{0,d})
            quad.append((1800,scale(Rat(1,4),add(X[0,d],X[d,0],X[e,f],X[f,e]))))
        for d in V:
            f,g=triangles(d,X)
            quad.append((zeta+200*(d in (0,1)),scale(Rat(1,2),add(f,minus(g)))))
    plus,neg,coeff=formula(case)
    coord=neg+list(X.values())
    # Functionals multiplied by U*D (here U is S). For independent
    # replay tangent errors are bounded globally, chords used exactly.
    for site in forest+sum(cycles,[])+list(X.values())+[f for f,_ in plus]:
        assert sum(abs(h) for h in site)<=100*J
    capC=Rat(25,6)**3/54
    assert (D*capC).denominator==1
    def check(data,test=None,box=None):
        x,m=data
        assert len(x)==15 and all(type(a)==int for a in x+m) and min(m)>=0
        assert len(m)==(20 if test else 56)
        radius=16 if test else 2
        # Build a linear part plus a list of positive exponentials
        # and a list of negative ones. Linear part in units 1/(S^2 D J).
        cst=-(m[1]*D+sum(m[2:6])*int(D*capC))*S*J
        vec=[0]*15
        for d,r in zip(m[15:20],[j,-i,cap,0,1000]):
            cst-=d*D*(S//1000)*r*J
        vec[12]=D*J*(m[15]-m[16])
        vec[13]=D*J*(m[17]-m[18])
        vec[14]=D*J*(m[14]-m[19])
        if m[14]:
            for cost,f in quad:
                q=sum(a*h for a,h in zip(f,x))
                den=3600*S*J
                assert D%den==0
                rate=cost*m[14]*(D//den)
                cst-=rate*q*q
                for idx,y in enumerate(f):vec[idx]+=rate*2*q*y
        weights=[]
        if m[1]: weights.extend((f,m[1]*(D//64)) for f in forest)
        for h in V:
            if m[2+h]: weights.extend((f,m[2+h]*(D//2)) for f in cycles[h])
            q=D*(m[6+h]-m[10+h])
            cst-=3*q*S*J
            vec[13]-=q*J
            if m[6+h]: weights.extend((X[h,e],D*m[6+h]) for e in V if e!=h)
        if test:
            f,a=test
            assert m[0]==S and not any(m[10:14])
            cst-=a*S*D*J
            for n in range(15):vec[n]+=f[n]*S*D
        else:
            weights.extend((f,m[0]*z) for f,z in plus)
            for n,(f,(l,u)) in enumerate(zip(coord,box)):
                if m[20+n] or m[38+n]:
                    cst+=D*J*(l*m[38+n]-u*m[20+n])
                    for e in range(15):
                        vec[e]+=f[e]*D*(m[20+n]-m[38+n])
        # Tangent minorants. 1+8+16*100 < 2000.
        cst*=H
        grad=[g*H for g in vec]
        for f,r in weights:
            if not r: continue
            site=sum(a*h for a,h in zip(f,x))
            expval=exponential(site)
            cst+=r*(expval*(S*J-site)-6600*2000*S*J)
            for n in range(15):grad[n]+=r*expval*f[n]
        denominator=1
        if box:
            cs=[m[0]*a for a in coeff]+[m[h]*D for h in range(10,14) for _ in range(3)]
            denominator=lcm(*(u-l for (l,u),d in zip(box,cs) if d))
            cst*=denominator;grad=[g*denominator for g in grad]
            for f,(l,u),d in zip(coord,box,cs):
                if d:
                    z=denominator//(u-l)*d*S
                    cst-=z*J*(u*upper(l)-l*upper(u))
                    step=z*(upper(u)-upper(l))
                    for n in range(15):grad[n]-=step*f[n]
        assert (cst-radius*S*sum(map(abs,grad)))*10**7 > denominator*S*S*D*J*H

    roots=record['roots']
    small,big=record['lo'],record['hi']
    assert len(roots)==14 and len(small)==len(big)==7
    assert all(type(a)==int for a in small+big)
    for n,(l,u) in enumerate(zip(small,big)):
        assert -8*S<=l<u<=8*S
        check(roots[2*n],test=(coord[n],l))
        check(roots[2*n+1],test=(minus(coord[n]),-u))
    assert small[-1]>=-2*S and big[-1]<=2*S
    todo=[list(zip(small,big))+[(small[-1],big[-1])]*11]
    count=0
    for node in record['nodes']:
        domain=todo.pop()
        if len(node)==3:
            n,v,flag=node
            assert type(n)==type(v)==int and 0<=n<18 and flag==0
            l,u=domain[n]
            assert l<v<u
            for interval in [(v,u),(l,v)]:
                child=domain.copy();child[n]=interval;todo.append(child)
        else:
            check(node,box=domain)
            count+=1
    assert not todo
    return case,count

def run(path):
    with gzip.open(path) as f: return audit(json.load(f))

if __name__=='__main__':
    paths=sorted((Path(__file__).parent/'proof').glob('*.json.gz'))
    with Pool(int(sys.argv[1]) if sys.argv[1:] else 3) as pool:
        hits=pool.map(run,paths)
    for p in (1,4):
        cover=Counter()
        for case,n in hits:
            if case[4]==p:cover.update(range(case[0],case[1]))
        assert cover==Counter(range(980))
    for case,n in hits: print(case,n,'leaves')
    print('PASS:',sum(n for _,n in hits),'leaves and',14*len(hits),'initial tests.')
