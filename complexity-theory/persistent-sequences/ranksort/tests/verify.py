"""Deterministic differential checks, including over branched rebuild state."""
import collections, itertools, json, random
import ranksort as rs
from math import isqrt

stats = collections.Counter()

def equal(v,a,full=False):
    assert len(v)==len(a)
    assert v.root.h.s==sum(a)
    assert [v.get(i) for i in range(len(a))]==a
    if full:
        assert v.materialize()==a
        stats['frozen_arrays']+=1
    stats['checked_versions']+=1

def validate(t,w):
    seen=set()
    def visit(t):
        if t in seen: return
        seen.add(t)
        if t.kind=='J':
            a,b=t.left,t.right
            assert abs(a.height-b.height)<=1
            assert t.height==1+max(a.height,b.height)
            assert t.h.n==a.h.n+b.h.n
            visit(a)
            visit(b)
        else:
            assert t.height==1
        x=[rs.point(t,i,w) for i in range(t.h.n)]
        assert t.h.s==sum(x)
        seq=rs.order([t.h])
        for z in (0,1,max(x),sum(x)//len(x),1<<w):
            y=[a for a in x if a<z]
            assert rs.eval_all(seq,z)[t.h]==(len(y),sum(y))
        stats['validated_nodes']+=1
    visit(t)

def check_queries(v,a,rng):
    i,j=sorted(rng.choices(range(len(v)+1),k=2))
    l,r=sorted([rng.randrange((1<<v.bits)+1) for _ in range(2)])
    y=[x for x in a[i:j] if l<=x<r]
    assert v.stats(i,j,l,r)==(len(y),sum(y))
    assert v.stats(i,j)==(j-i,sum(a[i:j]))
    k=rng.randrange(j-i+1)
    assert v.smallest_sum(i,j,k)==sum(sorted(a[i:j])[:k])
    stats['range_queries']+=3
    if i<j:
        k=rng.randrange(j-i)
        assert v.quantile(i,j,k)==sorted(a[i:j])[k]
        stats['range_queries']+=1

def step(v,a,rng):
    n,w=len(a),v.bits
    i,j=sorted(rng.choices(range(n+1),k=2))
    if rng.random()<.18: i,j=0,n
    op=rng.choice(('asc','desc','clip','copy','move','rev','set','fill','copy','clip'))
    y=a.copy()
    if op in ('asc','desc'):
        u=v.sort(i,j,op=='desc')
        y[i:j]=sorted(y[i:j],reverse=op=='desc')
    if op=='clip':
        l,r=sorted([rng.randrange(1<<w) for _ in range(2)])
        u=v.clip(i,j,l,r)
        y[i:j]=[max(l,min(r,x)) for x in y[i:j]]
    if op=='copy':
        p=rng.randrange(n-j+i+1)
        u=v.copy(p,i,j-i)
        y[i:j]=a[p:p+j-i]
    if op=='move':
        p=rng.randrange(n-j+i+1)
        u=v.move(i,j,p)
        del y[i:j]
        y[p:p]=a[i:j]
    if op=='rev':
        u=v.reverse(i,j)
        y[i:j]=reversed(y[i:j])
    if op=='set':
        p=rng.randrange(n)
        y[p]=rng.randrange(1<<w)
        u=v.set(p,y[p])
    if op=='fill':
        x=rng.randrange(1<<w)
        u=v.fill(i,j,x)
        y[i:j]=[x]*(j-i)
    stats['updates']+=1
    stats['from_'+v.phase]+=1
    return u,y

def fuzz():
    rng=random.Random(871231)
    for n,w,k,num in [(1,1,1,240),(2,6,1,240),(3,2,2,500),(7,3,7,800),
                      (16,4,4,1000),(31,7,6,1300),(61,8,9,1200),
                      (100,10,15,700),(209,12,7,440),(27,64,6,150)]:
        a=[rng.randrange(1<<w) for _ in range(n)]
        v=rs.Version.build(a,w,k)
        old=[(v,a)]
        for z in range(num):
            if rng.random()<.12:
                v,a=rng.choice(old)
                stats['random_forks']+=1
            u,b=step(v,a,rng)
            equal(u,b,z%9==0)
            if z%23==0:
                validate(u.root,w)
                equal(v,a)
            if z%7==0:
                old.append((u,b))
                prev,s=rng.choice(old)
                equal(prev,s)
            for _ in range(2):
                check_queries(u,b,rng)
            v,a=u,b
        for v,a in old:
            equal(v,a)

def exhaust():
    for a in itertools.product(range(3),repeat=4):
        v=rs.Version.build(a,2,2)
        for i in range(4):
            for j in range(i+1,5):
                for desc in [False,True]:
                    u=v.sort(i,j,desc)
                    b=list(a[:i])+sorted(a[i:j],reverse=desc)+list(a[j:])
                    for m in range(5):
                        t=u.copy(0,4-m,m).clip(1,4,1,2)
                        y=b[:4-m]+b[:m]
                        y[1:]=[max(1,x) for x in y[1:]]
                        equal(t,y,True)
                        stats['ternary_traces']+=1

def stress():
    rng=random.Random(2742)
    n=421
    a=[rng.randrange(1<<16) for i in range(n)]
    v=rs.Version.build(a,16,25).sort(0,n)
    a.sort()
    for i in range(275):
        if i%3==0:
            v=v.copy(0,1,n-1)
            a[1:]=a[:-1]
        elif i%3==1:
            v=v.sort(0,n,True)
            a.sort(reverse=True)
        else:
            l=i*13
            v=v.clip(1,n-1,l,65535-l)
            a[1:-1]=[max(l,min(65535-l,x)) for x in a[1:-1]]
        if i%9==0: equal(v,a,True)
        if v.phase!='warm' and v.age in [1,12,24]:
            for _ in range(3):
                child,b=v,a
                for _ in range(3):
                    child,b=step(child,b,rng)
                equal(child,b,True)
                stats['forced_forks']+=1
        stats['stress_updates']+=1
    # The same leaf occurs under different caps, orientations and positions.
    a=[i*19%257 for i in range(512)]
    v=rs.Version.build(a,10,64).sort(0,8)
    a[:8]=sorted(a[:8])
    for i in (8,16,32,64,128,256):
        v=v.copy(0,i,i)
        a[i:i+i]=a[:i]
    for i in range(0,512,32):
        v=v.clip(i,i+32,i//5,110).reverse(i,i+32)
        a[i:i+32]=[min(110,max(i//5,x)) for x in reversed(a[i:i+32])]
    equal(v,a,True)
    validate(v.root,10)

def reduction():
    for r,c in [(2,3),(3,2),(3,3)]:
        for m in itertools.product(range(2),repeat=r*c):
            a=[2*c*i+c*m[i*c+j]+j for j in range(c) for i in range(r)]
            v=rs.Version.build(a,(2*c*r).bit_length())
            for vec in itertools.product(range(2),repeat=c):
                t=v
                q=0
                for j,on in enumerate(vec):
                    if on:
                        t=t.reverse(q*r,(j+1)*r)
                        q+=1
                t=t.sort(0,r*q)
                got=[int(q>0 and t.get(q*(i+1)-1)>=2*c*i+c) for i in range(r)]
                assert got==[int(any(m[i*c+j] and vec[j] for j in range(c))) for i in range(r)]
                stats['matrix_vector_products']+=1

def invalid():
    v=rs.Version.build([2,1,3],2)
    for f in [lambda:v.quantile(1,1,0),lambda:v.clip(0,1,3,2),
              lambda:v.get(-1),lambda:v.copy(2,1,2),lambda:v.move(1,3,2),
              lambda:v.sort(0,4),lambda:v.fill(0,2,4),lambda:v.stats(1,2,2,1)]:
        try: f()
        except (IndexError,ValueError): stats['rejected_calls']+=1
        else: raise AssertionError('invalid call was accepted')
    equal(v,[2,1,3],True)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('assertions required')
    invalid()
    exhaust()
    fuzz()
    stress()
    reduction()
    print(json.dumps(dict(stats),indent=2,sort_keys=True))
