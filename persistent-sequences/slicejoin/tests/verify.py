"""Value, persistence, routing and density oracles, no external dependencies."""
from collections import Counter
from itertools import accumulate
from types import SimpleNamespace
import random,json
import slicejoin as s

rng=random.Random(20261213)
stats=Counter()

# This test measure records the whole string via an exact base-13 expansion
# including its length. Apply x -> 11-x or assign x. This is an exact small
# test oracle. It is intentionally not a constant-word policy.
def product(x,y):
    return x[0]*y[0],x[1]*y[0]+y[1]
def act_summary(a,n,x):
    return x[0],a[0]*x[1]+a[1]*((x[0]-1)//12)
am=s.ActedMonoid((1,0),product,lambda x:(13,x),(1,0),
    lambda a,b:(a[0]*b[0],a[0]*b[1]+a[1]),lambda a,x:a[0]*x+a[1],act_summary)
def code(a):
    x=0
    for c in a: x=x*13+c
    return 13**len(a),x

def check_cuts(pref):
    n=pref[-1]
    # K+1 internal cuts fit a window of m cells iff last-first <= m-2.
    for j in range(4,(n-1).bit_length()+1):
        m=2**j
        k=max(8,(m+(j+1)**2-1)//(j+1)**2)
        for i in range(1,len(pref)-1-k):
            assert pref[i+k]-pref[i]>=m-1,(j,k,pref,i)
        if k>=len(pref)-2: break

def audit(t,full=False):
    seen=set()
    def visit(v):
        b=v.b
        assert 0<=v.start and v.n>0 and v.start+v.n<=b.n and v.d.size==v.n
        if b in seen: return
        seen.add(b)
        if not b.level: return
        p=[0]+list(accumulate(x.n for x in b.data))
        assert tuple(p)==b.pref and p[-1]==b.n
        check_cuts(p)
        stats['pages_checked']+=1
        stats['router_'+('scan' if not b.route else 'stride' if b.route[0]>0 else 'packed')]+=1
        for i,z in enumerate(b.data):
            assert z.b.level==b.level-1
            for h in (range(p[i],p[i+1]) if full else (p[i],p[i+1]-1)):
                assert s._loc(b,h)==i
            visit(z)
    if t._v: visit(t._v)

def eq(t,a):
    assert t.to_list()==a and len(t)==len(a)
    assert (t.measure_all(),t.dual_summary().rev)==(code(a),code(a[::-1]))
    for _ in range(2):
        i,j=sorted(rng.choices(range(len(a)+1),k=2))
        x=t.query_range_dual(i,j)
        assert (x.fwd,x.rev)==(code(a[i:j]),code(a[i:j][::-1]))
        assert t.is_palindrome(i,j)==(a[i:j]==a[i:j][::-1])
        stats['dual_ranges']+=1
    stats['versions_checked']+=1

def fuzz():
    saved=[]
    for n in (0,1,29,110,351):
        a=[rng.randrange(12) for _ in range(n)]
        saved.append((s.SliceJoin.from_list(a,am),a))
    t,a=saved[-1]
    for z in range(6500):
        if rng.randrange(7)==0:
            t,a=rng.choice(saved)
            stats['old_parent']+=1
        before=t,a
        i,j=sorted(rng.choices(range(len(a)+1),k=2))
        act=rng.choice([(-1,11),(0,rng.randrange(12)),(1,0)])
        p=rng.randrange(13)
        if not a: p=0
        if p==0:
            x=rng.randrange(12)
            t=t.push_right(x);a=a+[x]
        elif p==1:
            x=rng.randrange(12)
            t=t.push_left(x);a=[x]+a
        elif p==2:
            x,t=t.pop_left(); assert x==a[0];a=a[1:]
        elif p==3:
            t,x=t.pop_right(); assert x==a[-1];a=a[:-1]
        elif p==4:
            t=t.reverse();a=a[::-1]
        elif p==5:
            t=t.apply_all(act);a=[am.a_apply_elem(act,c) for c in a]
        elif p==6:
            t=t.apply_range(i,j,act);a=a[:i]+[am.a_apply_elem(act,c) for c in a[i:j]]+a[j:]
        elif p==7:
            t=t.reverse_range(i,j);a=a[:i]+a[i:j][::-1]+a[j:]
        elif p==8:
            u,v=t.split_at(j)
            if 0<j<len(a):
                assert u._v.b is v._v.b is t._v.b
                stats['shared_splits']+=1
            eq(u,a[:j]);eq(v,a[j:])
            t=v.concat(u);a=a[j:]+a[:j]
        elif p==9:
            t=t.slice(i,j);a=a[i:j]
        elif p==10:
            u,b=rng.choice(saved)
            t=t.replace(i,j,u);a=a[:i]+b+a[j:]
        elif p==11:
            t=t.concat(t);a=a+a
        else:
            u,b=rng.choice(saved)
            t=t.concat(u);a=a+b
        if len(a)>530:
            eq(t,a)
            h=rng.randrange(len(a)-400)
            t=t.slice(h,h+400);a=a[h:h+400]
        eq(t,a)
        if z%9==0:
            saved.append((t,a))
            eq(*before)
            audit(t,True)
        if z%101==0: eq(t.compact(),a)
        stats['edits']+=1
    for old,y in saved: eq(old,y)

def all_layouts():
    # All ordered pairs of compositions of lengths 1..9 are legal inputs.
    # Run the actual thinning kernel on lengths in isolation.
    layouts=[]
    for n in range(1,10):
        for mask in range(1<<(n-1)):
            p=[0]+[x for x in range(1,n) if mask>>(x-1)&1]+[n]
            layouts.append([SimpleNamespace(n=j-i) for i,j in zip(p,p[1:])])
    save=s._cat
    try:
        s._cat=lambda x,y:SimpleNamespace(n=x.n+y.n)
        for u in layouts:
            for v in layouts:
                x,y=u[::-1],v[::-1]
                n=sum(a.n for a in u+v)
                for j in range(4,(n-1).bit_length()+1):
                    m=1<<j
                    k=s.quota(j)
                    if s._near(x,m)+s._near(y,m)+1>k:
                        for t in (x,y):
                            s._thin(t,False,m,2*s.quota(j-1)+1-k,(4*m+k-1)//k)
                p=[0]+list(accumulate(a.n for a in x[::-1]+y))
                assert p[-1]==n
                check_cuts(p)
                stats['layout_pairs']+=1
    finally: s._cat=save

def scale_stress():
    # Real branching, including many levels at which K_j exceeds the floor.
    m=s.make_affine_sum_monoid()
    for n in (1024,4096,32768,65536):
        a=list(range(n))
        t=s.SliceJoin.from_list(a,m)
        audit(t,True)
        keep=[(t,a)]
        for z in range(220):
            l,r=sorted(rng.sample(range(n+1),2))
            if z%4==0:
                x,y=t.split_at(l)
                t=y.concat(x);a=a[l:]+a[:l]
            elif z%4==1:
                t=t.reverse_range(l,r);a=a[:l]+a[l:r][::-1]+a[r:]
            elif z%4==2:
                t=t.apply_range(l,r,(-1,5));a=a[:l]+[5-x for x in a[l:r]]+a[r:]
            else:
                v,b=rng.choice(keep)
                src=rng.randrange(n-(r-l)+1)
                t=t.replace(l,r,v.slice(src,src+r-l))
                a=a[:l]+b[src:src+r-l]+a[r:]
            assert t.measure_all()==sum(a) and t.query_range(l,r)==sum(a[l:r])
            audit(t)
            if z%39==0:
                assert t.to_list()==a
                keep.append((t,a))
            stats['scale_edits']+=1
        for u,b in keep: assert u.to_list()==b

def growing():
    # Repeated self-concatenation. Many logical occurrences share cells.
    m=s.make_affine_sum_monoid()
    t=s.SliceJoin.from_list([3],m)
    for j in range(18):
        t=t.concat(t.reverse().apply_all((-1,7)))
        assert t.measure_all()==7*(1<<j)
        audit(t)
        stats['doublings']+=1
    assert t[0]==3 and len(t)==262144
    b=t.slice(14,16)
    assert b._v.b is t._v.b
    assert b.compact()._v.b is not t._v.b

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    all_layouts()
    fuzz()
    scale_stress()
    growing()
    print(json.dumps(dict(stats),indent=2,sort_keys=True))
