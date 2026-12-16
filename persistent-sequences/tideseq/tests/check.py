"""Differential and representation checks, including in-flight jobs."""
import random, collections, json, itertools
import tideseq as s

stats=collections.Counter()
rand=random.Random(130722)
def base(code):
    b=h=0
    for x in code:
        h=h*13+x
        b+=1
    return 13**b,h

def apply(a,n,x):
    return x[0],a[0]*x[1]+a[1]*((x[0]-1)//12)

p=s.ActedMonoid((1,0),lambda x,y:(x[0]*y[0],x[1]*y[0]+y[1]),lambda x:(13,x),
                (1,0),lambda a,b:(a[0]*b[0],a[0]*b[1]+a[1]),lambda a,x:a[0]*x+a[1],apply)

def audit_tree(t):
    seen=set()
    def go(v,root=False):
        if not v: return
        if not root: assert v.n>=v.w
        if id(v) in seen: return
        seen.add(id(v))
        assert v.n<4*v.w and v.d.size==v.n
        stats['nodes']+=1
        if v.h==0:
            assert v.w==v.n==1
            return
        assert v.w==v.data[0].w*s._base(v.h,t.k) and len(v.data)>=2
        assert v.off[0]==0 and v.off[-1]==v.n
        for j,c in enumerate(v.data):
            assert c.h+1==v.h and c.n==v.off[j+1]-v.off[j]
            assert s._loc(v,v.off[j])==j==s._loc(v,v.off[j+1]-1)
            go(c)
    go(t._c,True)

def check(t,a,deep=False):
    assert len(t)==len(a)
    assert t.to_list()==a
    d=t.dual_summary()
    assert (d.fwd,d.rev)==(base(a),base(a[::-1]))
    for _ in range(2):
        i,j=sorted(rand.choices(range(len(a)+1),k=2))
        v=t.query_range_dual(i,j)
        assert (v.fwd,v.rev)==(base(a[i:j]),base(a[i:j][::-1]))
        if a:
            z=rand.randrange(-len(a),len(a))
            assert t[z]==a[z]
    stats['verified_states']+=1
    if deep: audit_tree(t)
    if isinstance(t,s.TideSeq) and t._e:
        e=t._e
        stats['heavy' if e.heavy else 'light']+=1
        stats['pending' if not isinstance(e.job,s._Done) else 'ready']+=1
        if e.left or e.right: stats['uncaught']+=1
        if not deep: return
        # Independently finish the currently saved program, clip any debt,
        # project all tags and put back the two live push stacks.
        u,v,w=s._drain(e.job)
        b=s._items(p,(u,))[e.left:]+s._values(p,v)+s._items(p,(w,))[e.right:][::-1]
        b=[p.a_apply_elem(e.post,x) for x in b]
        b=s._items(p,t._l[:1])+b+s._items(p,t._r[:1])[::-1]
        assert (b[::-1] if t._rev else b)==a
        stats['projection']+=1

def run(cls,k):
    a=[rand.randrange(12) for _ in range(179)]
    t=cls.from_list(a,p,k)
    old=[(t,a)]
    for j in range(3000):
        if j%33==0: t,a=rand.choice(old)
        i,z=sorted(rand.choices(range(len(a)+1),k=2))
        op=rand.randrange(25)
        if not a: op=0
        x=rand.randrange(12)
        if op<4:
            t=t.push_left(x)
            a=[x]+a
        elif op<8:
            t=t.push_right(x)
            a=a+[x]
        elif op<11:
            y,t=t.pop_left()
            assert a[0]==y
            a=a[1:]
        elif op<14:
            t,y=t.pop_right()
            assert a[-1]==y
            a=a[:-1]
        elif op==14:
            t=t.reverse()
            a=a[::-1]
        elif op==15:
            t=t.apply_all((0,x))
            a=[x]*len(a)
        elif op==16:
            t=t.apply_all((-1,11))
            a=[11-y for y in a]
        elif op==17:
            t=t.reverse_range(i,z)
            a=a[:i]+a[i:z][::-1]+a[z:]
        elif op==18:
            t=t.apply_range(i,z,(0,x))
            a=a[:i]+[x]*(z-i)+a[z:]
        elif op==19:
            u,v=t.split_at(i)
            check(u,a[:i],True)
            check(v,a[i:],True)
            t=v.concat(u)
            a=a[i:]+a[:i]
        elif op==20:
            t=t.slice(i,z)
            a=a[i:z]
        elif op==21:
            u,b=rand.choice(old)
            t=t.replace(i,z,u)
            a=a[:i]+b+a[z:]
        elif op==22:
            t=t.concat(t.reverse())
            a=a+a[::-1]
        elif op==23:
            u,b=rand.choice(old)
            t=t.concat(u)
            a=a+b
        else:
            t=t.apply_range(i,z,(-1,11))
            a=a[:i]+[11-y for y in a[i:z]]+a[z:]
        if len(a)>540:
            check(t,a)
            t=t.slice(38,438)
            a=a[38:438]
        if j%11==0: old.append((t,a))
        check(t,a,j%17==0)
        stats['random_ops']+=1
    for t,a in old: check(t,a,True)

def epochs(k):
    a=[i%12 for i in range(900)]
    t=s.TideSeq.from_list(a,p,k)
    saved=[]
    for j in range(3450):
        if j%6==1:
            t=t.reverse()
            a=a[::-1]
        if j%9==3:
            t=t.apply_all((-1,11))
            a=[11-v for v in a]
        if j%37==5:
            t=t.apply_all((0,4))
            a=[4]*len(a)
        if j%20==0: saved.append((t,a))
        if j<600 or j>=2700:
            if t._rev: t=t.push_right(5);a=a+[5]
            else: t=t.push_left(5);a=[5]+a
        elif not a or (j>=2070 and j%3==1):
            t=t.push_right(9)
            a=a+[9]
        elif t._rev: t,y=t.pop_right();assert y==a[-1];a=a[:-1]
        else: y,t=t.pop_left();assert y==a[0];a=a[1:]
        if j%13==0: check(t,a,True)
        stats['stream_ops']+=1
    for t,a in saved:
        check(t,a,True)
        u,b=t,a
        for j in range(7):
            u=u.apply_all((0,j)).reverse().push_right(7)
            b=[j]*len(b)+[7]
        check(u,b,True)

def enumerate_forks():
    for n in [30,31,32,33,63,64,65,289,578,4097]:
        a=[i%12 for i in range(n)]
        t=s.TideSeq.from_list(a,p,1)
        def go(t,a,d):
            if not d:
                stats['forks']+=1
                assert t.to_list()==a and t.measure_all()==base(a)
                return
            q=t.reverse().apply_all((-1,11))
            b=[11-x for x in a[::-1]]
            go(t.push_left(2),[2]+a,d-1)
            go(q.push_right(3),b+[3],d-1)
            go(t.pop_right()[0],a[:-1],d-1)
            go(q.pop_left()[1],b[1:],d-1)
        go(t,a,4 if n<=600 else 3)
        check(t,a,True)

def tower(k):
    policy=s.make_affine_sum_monoid()
    t=s.TideSeq.from_list([1],policy,k)
    for j in range(1,61):
        t=t.concat(t)
        assert len(t)==1<<j
        u=t
        if j%4==0 and j>=8:
            for step in range(93):
                if step<31: u=u.push_right(1)
                else: u=u.pop_left()[1]
                if step%9==1: u=u.reverse().apply_all((0,1))
                assert u.measure_all()==len(u) and u[len(u)//2]==1
                stats['tower_ticks']+=1
            i=rand.randrange(len(u)+1)
            l,r=u.split_at(i)
            assert len(l)==l.measure_all()==i and len(r)==r.measure_all()==len(u)-i
            assert u.query_range(0,i)==i
            audit_tree(l)
            audit_tree(r)
            audit_tree(u)
        stats['doublings']+=1
    stats['max_length']=len(t)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable assertions')
    for cls in (s.TideSeq,s.TideTree):
        for k in (0,1,2): run(cls,k)
    for k in (0,1,2): epochs(k)
    enumerate_forks()
    for k in (0,1,2): tower(k)
    print(json.dumps(dict(stats),indent=2,sort_keys=True))
