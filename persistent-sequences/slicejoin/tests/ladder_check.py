import json,random,collections
from ladder import Ladder,weight
from verify import am,code
from slicejoin import make_affine_sum_monoid

r=random.Random(1268)
data=collections.Counter()
def check(t):
    seen=set()
    def visit(v,root):
        b=v.b
        h=b.level
        assert v.start==0 and v.n==b.n
        assert b.n<4*weight(h,t.d)
        if not root: assert b.n>=weight(h,t.d)
        if b in seen: return
        seen.add(b)
        data['nodes']+=1
        if h==0:
            assert b.n==1
            return
        assert len(b.data)>=2 and sum(z.n for z in b.data)==v.n
        for c in b.data:
            assert c.b.level==h-1
            visit(c,False)
    if t._v: visit(t._v,True)

def fuzz(d):
    a=[r.randrange(12) for _ in range(127)]
    t=Ladder.from_list(a,am,d)
    old=[(t,a)]
    for i in range(1500):
        if i%19==2: t,a=r.choice(old)
        j,k=sorted(r.choices(range(len(a)+1),k=2))
        op=r.randrange(8)
        if op==0:
            x,y=t.split_at(j)
            check(x);check(y)
            assert x.to_list()==a[:j] and y.to_list()==a[j:]
            t=y.concat(x);a=a[j:]+a[:j]
        elif op==1:
            t=t.reverse_range(j,k)
            a=a[:j]+a[j:k][::-1]+a[k:]
        elif op==2:
            t=t.apply_range(j,k,(-1,11))
            a=a[:j]+[11-v for v in a[j:k]]+a[k:]
        elif op==3:
            t=t.reverse().apply_all((0,3))
            a=[3]*len(a)
        elif op==4:
            u,b=r.choice(old)
            t=t.concat(u);a=a+b
        elif op==5 and a:
            x,t=t.pop_left()
            assert x==a[0];a=a[1:]
        elif op==6:
            t=t.slice(j,k);a=a[j:k]
        else:
            t=t.push_left(5).push_right(7);a=[5]+a+[7]
        if len(t)>420: t=t.slice(0,400);a=a[:400]
        if i%10==0: old.append((t,a))
        check(t)
        assert t.to_list()==a and t.measure_all()==code(a)
        j,k=sorted(r.choices(range(len(a)+1),k=2))
        assert t.query_range(j,k)==code(a[j:k])
        data['edits_checked']+=1
    for t,a in old: assert t.to_list()==a
    a=[3,8,5]
    t=Ladder.from_list(a,make_affine_sum_monoid(),d)
    for i in range(31):
        t=t.concat(t)
        check(t)
        p=r.randrange(len(t))
        x,y=t.split_at(p)
        check(x);check(y)
        assert x.measure_all()==(p//3)*16+sum(a[:p%3])
        assert x.measure_all()+y.measure_all()==t.measure_all()
        assert t[p]==a[p%3]
        data['tower_splits']+=1
    data['largest_length']=len(t)
def near_overflow():
    # A join along a taller spine can encounter two regular roots at
    # rank 2 with total mass 507, leaving little slack below 2*256.
    from slicejoin import _raw,_page
    m=make_affine_sum_monoid()
    leaf=_raw(m,[1])
    def node(counts):
        return _page(m,2,[_page(m,1,[leaf]*z) for z in counts])
    a=node([25]*9+[28])
    b=node([25]*9+[29])
    top=_page(m,3,[a,a])
    for x,y in ((top,b),(b,top)):
        t=Ladder(m,x).concat(Ladder(m,y))
        check(t)
        assert t.to_list()==[1]*760
        data['overflow_regressions']+=1

if __name__=='__main__':
    near_overflow()
    for d in (2,3,4): fuzz(d)
    print(json.dumps(dict(data),sort_keys=True,indent=2))
