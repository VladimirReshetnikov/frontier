"""Confirm the higher level invariant, rank directories and value semantics."""
from deepjoin import DeepJoin,quota3,_sparse
from slicejoin import _loc,quota,make_affine_sum_monoid,SliceJoin
from verify import am,code
from collections import Counter
import random,json

s=Counter()
rng=random.Random(716314)
def audit(t):
    seen=set()
    def visit(v):
        b=v.b
        if b in seen or b.level==0: return
        seen.add(b)
        fn=quota3 if b.level>=3 else quota
        p=b.pref
        assert b.n==p[-1] and p[0]==0
        for j in range(4,(b.n-1).bit_length()+1):
            k=fn(j)
            if k>=len(p)-2: break
            for u in range(1,len(p)-k-1):
                assert p[u+k]-p[u]>=(1<<j)-1
        s['pages']+=1
        if b.level>=3 and b.route: s['sparse_pages']+=1
        for i,x in enumerate(b.data):
            assert p[i+1]-p[i]==x.n and x.b.level==b.level-1
            assert _loc(b,p[i])==_loc(b,p[i+1]-1)==i
            visit(x)
    if t._v: visit(t._v)

def run(depth,n,steps):
    exact=n<500
    alg=am if exact else make_affine_sum_monoid()
    measure=code if exact else sum
    a=[rng.randrange(12) for _ in range(n)]
    t=DeepJoin.from_list(a,alg,depth)
    saved=[(t,a)]
    for j in range(steps):
        if j%31==30: t,a=rng.choice(saved)
        i,k=sorted(rng.sample(range(n+1),2))
        if j%5==0:
            x,y=t.split_at(i)
            t=y.concat(x)
            a=a[i:]+a[:i]
        elif j%5==1:
            t=t.reverse_range(i,k)
            a=a[:i]+a[i:k][::-1]+a[k:]
        elif j%5==2:
            t=t.apply_range(i,k,(-1,11))
            a=a[:i]+[11-z for z in a[i:k]]+a[k:]
        elif j%5==3:
            u,b=rng.choice(saved)
            t=t.replace(i,k,u.slice(i,k).reverse().apply_all((0,3)))
            a=a[:i]+[3]*(k-i)+a[k:]
        else:
            y=t.push_right(4).reverse().push_left(8)
            assert y.pop_left()[0]==8
            t=y.slice(1,n+1)
            a=[4]+a[:0:-1]
        assert len(t)==n and t.depth==depth
        assert t.measure_all()==measure(a) and t.query_range_dual(i,k).rev==measure(a[i:k][::-1])
        assert t[i]==a[i]
        audit(t)
        if j%45==0:
            saved.append((t,a))
            assert t.to_list()==a
        s['edits']+=1
    for t,a in saved: assert t.to_list()==a
    assert t.compact().to_list()==a

if __name__=='__main__':
    for n in (97,403,4097,16384,77777):
        p=[0]+sorted(rng.sample(range(1,n),min(100,n-2)))+[n]
        d=_sparse(p)[1]
        for j in range(len(p)-1):
            for z in range(p[j],p[j+1]):
                assert d[z]==j
                s['rank_queries']+=1
    for h in (3,4,5):
        run(h,167,700)
        run(h,65536,160)
    try: SliceJoin.empty(am).concat(DeepJoin.empty(am))
    except ValueError: pass
    else: raise AssertionError
    print(json.dumps(s,indent=2,sort_keys=True))
