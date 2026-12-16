"""TideSeq. Strict, fully persistent measured sequences. See the paper for costs.

A policy has the same seven fields as the SliceJoin ActedMonoid. Every operation
uses the same policy instance. k=0 selects bounded arity. k>=1 selects growing
arity with exponent 1/k. No mutable job, global cache or generator is used.
"""
from __future__ import annotations
from typing import NamedTuple, Any
from dataclasses import dataclass


class ActedMonoid(NamedTuple):
    m_id: Any
    m_combine: Any
    m_elem: Any
    a_id: Any
    a_compose: Any
    a_apply_elem: Any
    a_apply_summary: Any


def make_affine_sum_monoid():
    return ActedMonoid(0, lambda x,y:x+y, lambda x:x, (1,0),
        lambda a,b:(a[0]*b[0],a[0]*b[1]+a[1]), lambda a,x:a[0]*x+a[1],
        lambda a,n,x:a[0]*x+a[1]*n)


class DualSummary(NamedTuple):
    size:int
    fwd:Any
    rev:Any


def _sum(p,x,y):
    if x is None: return y
    if y is None: return x
    return DualSummary(x.size+y.size,p.m_combine(x.fwd,y.fwd),p.m_combine(y.rev,x.rev))


def _image(p,d,flip,act):
    if d is None: return None
    f,r=(d.rev,d.fwd) if flip else (d.fwd,d.rev)
    if act!=p.a_id:
        f=p.a_apply_summary(act,d.size,f)
        r=p.a_apply_summary(act,d.size,r)
    return DualSummary(d.size,f,r)


def _prod(p,a,b):
    if a==p.a_id: return b
    if b==p.a_id: return a
    return p.a_compose(a,b)


@dataclass(frozen=True, slots=True)
class Cap:
    """Uniform ceiling on the ratio between consecutive rank thresholds."""
    limit:int
    def __post_init__(self):
        if type(self.limit) is not int or self.limit<8:
            raise ValueError('integer ceiling >= 8 required')


def _base(i,k):
    if type(k) is Cap:
        return min(k.limit,7+(1<<(i.bit_length()-1)))
    return 8 if k==0 else 7+(1<<((i.bit_length()-1)//k))


class _V(NamedTuple):
    h:int
    w:int
    n:int
    data:Any
    off:tuple
    route:tuple
    pre:tuple
    suf:tuple
    flip:bool
    tag:Any
    d:DualSummary


def _atom(p,x):
    y=p.m_elem(x)
    return _V(0,1,1,x,(),(),(),(),False,p.a_id,DualSummary(1,y,y))


def _act(p,v,f,a):
    if v is None or (not f and a==p.a_id): return v
    return _V(v.h,v.w,v.n,v.data,v.off,v.route,v.pre,v.suf,v.flip^f,
              _prod(p,a,v.tag),_image(p,v.d,f,a))


def _page(p,k,x):
    # x consists entirely of regular children at a common rank.
    assert len(x)>=2
    h=x[0].h+1
    stride=x[0].w
    w=stride*_base(h,k)
    pre=[None]
    off=[0]
    for a in x:
        pre.append(_sum(p,pre[-1],a.d))
        off.append(off[-1]+a.n)
    n=off[-1]
    assert n<4*w
    suf=[None]*(len(x)+1)
    for i in range(len(x)-1,-1,-1):
        suf[i]=_sum(p,x[i].d,suf[i+1])
    route=[]
    i=0
    for j in range(0,n,stride):
        while j>=off[i+1]: i+=1
        route.append(i)
    return _V(h,w,n,tuple(x),tuple(off),tuple(route),tuple(pre),tuple(suf),
              False,p.a_id,pre[-1])


def _parts(p,v):
    if not v.flip and v.tag==p.a_id: return v.data
    xs=reversed(v.data) if v.flip else v.data
    return tuple(_act(p,x,v.flip,v.tag) for x in xs)


def _loc(v,i):
    j=v.route[i//v.data[0].w]
    return j+(i>=v.off[j+1])


def _get(p,v,i):
    tag=p.a_id
    while v.h:
        tag=_prod(p,tag,v.tag)
        if v.flip: i=v.n-1-i
        j=_loc(v,i)
        i-=v.off[j]
        v=v.data[j]
    tag=_prod(p,tag,v.tag)
    return v.data if tag==p.a_id else p.a_apply_elem(tag,v.data)


def _range(p,v,l,r):
    if l==0 and r==v.n: return v.d
    if v.flip: l,r=v.n-r,v.n-l
    a,b=_loc(v,l),_loc(v,r-1)
    if a==b:
        d=_range(p,v.data[a],l-v.off[a],r-v.off[a])
    elif l==0:
        d=_sum(p,v.pre[b],_range(p,v.data[b],0,r-v.off[b]))
    elif r==v.n:
        d=_sum(p,_range(p,v.data[a],l-v.off[a],v.data[a].n),v.suf[a+1])
    else:
        d=_range(p,v.data[a],l-v.off[a],v.data[a].n)
        for j in range(a+1,b): d=_sum(p,d,v.data[j].d)
        d=_sum(p,d,_range(p,v.data[b],0,r-v.off[b]))
    return _image(p,d,v.flip,v.tag) if v.flip or v.tag!=p.a_id else d


def _pack(p,k,x):
    w=x[0].w*_base(x[0].h+1,k)
    n=sum(u.n for u in x)
    if n<4*w: return (_page(p,k,x),)
    assert n<5*w
    j=s=0
    while 2*(s+x[j].n)<=n:
        s+=x[j].n
        j+=1
    assert w<=s<4*w and w<=n-s<4*w
    return _page(p,k,x[:j]),_page(p,k,x[j:])


# Each constructor returns an unforced, immutable next step. A continuation
# either returns another suspended step or a _Done, never forces its successor.
class _Done(NamedTuple):
    value:Any


def _drain(job):
    while not isinstance(job,_Done): job=job()
    return job.value


def _seam(p,k,a,b,cont):
    def step():
        if a.h==b.h:
            if a.n>=a.w and b.n>=b.w: return cont((a,b))
            return cont(_pack(p,k,_parts(p,a)+_parts(p,b)))
        if a.h>b.h:
            x=_parts(p,a)
            return _seam(p,k,x[-1],b,lambda z: lambda: cont(_pack(p,k,x[:-1]+z)))
        x=_parts(p,b)
        return _seam(p,k,a,x[0],lambda z: lambda: cont(_pack(p,k,z+x[1:])))
    return step


def _join(p,k,a,b,cont):
    if a is None or b is None: return lambda: cont(a or b)
    return _seam(p,k,a,b,lambda z: lambda: cont(z[0] if len(z)==1 else _page(p,k,z)))


def _forest(p,k,z):
    if not z: return None
    return z[0] if len(z)==1 else _page(p,k,z)


def _cut(p,k,v,i,cont):
    def step():
        if i==0: return cont((None,v))
        if i==v.n: return cont((v,None))
        j=_loc(v,v.n-1-i if v.flip else i)
        s=v.n-v.off[j+1] if v.flip else v.off[j]
        x=_parts(p,v)
        if v.flip: j=len(x)-j-1
        a,b=_forest(p,k,x[:j]),_forest(p,k,x[j+1:])
        def resume(pair):
            def left(u):
                return _join(p,k,pair[1],b,lambda w: lambda: cont((u,w)))
            return _join(p,k,a,pair[0],left)
        return _cut(p,k,x[j],i-s,resume)
    return step


def _cat(p,k,a,b):
    return _drain(_join(p,k,a,b,_Done))


def _split(p,k,v,i):
    return _drain(_cut(p,k,v,i,_Done))


def _build(p,k,x):
    # Bulk load from consecutive groups. The final group absorbs any leftover
    # items whose mass would be too small to form another regular node.
    z=[_atom(p,a) for a in x]
    if not z: return None
    while len(z)>1:
        w=z[0].w*_base(z[0].h+1,k)
        if sum(v.n for v in z)<4*w: return _page(p,k,z)
        out=[]
        i=t=0
        for j,v in enumerate(z):
            t+=v.n
            if t>=w:
                out.append(z[i:j+1])
                i=j+1
                t=0
        if t: out[-1].extend(z[i:])
        z=[_page(p,k,g) for g in out]
    return z[0]


def _values(p,v):
    z=[]
    def go(t):
        if t.h:
            for child in _parts(p,t): go(child)
        else:
            z.append(_get(p,t,0))
    if v: go(v)
    return z


# End stacks are stored from the exposed end toward the centre.
class _S(NamedTuple):
    x:Any
    tail:Any
    tag:Any
    d:DualSummary


def _size(x): return x.d.size if x else 0


def _cons(p,x,t):
    y=p.m_elem(x)
    return _S(x,t,p.a_id,_sum(p,DualSummary(1,y,y),t.d if t else None))


def _mark(p,t,a):
    if t is None or a==p.a_id: return t
    return _S(t.x,t.tail,_prod(p,a,t.tag),_image(p,t.d,False,a))


def _uncons(p,t):
    if t.tag==p.a_id: return t.x,t.tail
    return p.a_apply_elem(t.tag,t.x),_mark(p,t.tail,t.tag)


def _stack(p,v):
    x=None
    for a in reversed(_values(p,v)): x=_cons(p,a,x)
    return x


def _total(ts): return sum(map(_size,ts))


def _fold(p,ts):
    z=None
    for t in ts:
        if t: z=_sum(p,z,t.d)
    return z


def _items(p,ts):
    out=[]
    for a in ts:
        while a:
            x,a=_uncons(p,a)
            out.append(x)
    return out


def _remove(p,ts):
    for j,t in enumerate(ts):
        if t:
            x,tail=_uncons(p,t)
            return x,ts[:j]+(tail,)+ts[j+1:],int(j>0)
    raise AssertionError('empty live guard')


def _srange(p,ts,i,j):
    z=None
    for t in ts:
        if i>=_size(t):
            i-=_size(t)
            j-=_size(t)
            continue
        while t and j:
            x,t=_uncons(p,t)
            if i<=0:
                y=p.m_elem(x)
                z=_sum(p,z,DualSummary(1,y,y))
            j-=1
            i-=1
        if j==0: break
    return z


def _sat(p,ts,i):
    for t in ts:
        if i<_size(t):
            while i:
                _,t=_uncons(p,t)
                i-=1
            return _uncons(p,t)[0]
        i-=_size(t)
    raise IndexError(i)


# Snapshot normalization. Every step is persistent. Each successor can be
# evaluated again from any old version without consuming the original.
def _move(p,a,b,cont):
    def step():
        if a is None: return cont(b)
        x,tail=_uncons(p,a)
        return _move(p,tail,_cons(p,x,b),cont)
    return step


def _combine(p,a,b,cont):
    if not a or not b: return lambda: cont(a or b)
    return _move(p,a,None,lambda y: _move(p,y,b,cont))


def _load(p,k,n,ts,cont):
    # Divide a small stack prefix by length. Return (tree, remaining stacks).
    def step():
        if n<=16:
            data=[]
            u=ts
            for _ in range(n):
                x,u,_=_remove(p,u)
                data.append(x)
            return cont((_build(p,k,data),u))
        def first(left):
            def second(right):
                return _join(p,k,left[0],right[0],lambda v: lambda: cont((v,right[1])))
            return _load(p,k,n-n//2,left[1],second)
        return _load(p,k,n//2,ts,first)
    return step


def _emit(p,todo,out,cont):
    # Pending work is a persistent linked stack, not a copied Python list.
    def step():
        if todo is None: return cont(out)
        v,t=todo
        if v.h==0: return _emit(p,t,_cons(p,_get(p,v,0),out),cont)
        for child in _parts(p,v): t=(child,t)
        return _emit(p,t,out,cont)
    return step


def _fix(p,k,m,ts,v,cont):
    # v is oriented toward the end being repaired. ts has at most two stacks.
    length=_total(ts)
    if 3*m<=length<=5*m:
        return _combine(p,ts[0],ts[1],lambda a: lambda: cont((a,v)))
    def trim(tree):
        def emit(pair):
            return _emit(p,(pair[0],None),None,lambda a: lambda: cont((a,pair[1])))
        return _cut(p,k,tree,4*m,emit)
    return _load(p,k,length,ts,lambda u: _join(p,k,u[0],v,trim))


def _plan(p,k,m,l,c,r):
    def left(z):
        a,v=z
        def right(q): return _Done((a,_act(p,q[1],True,p.a_id),q[0]))
        return _fix(p,k,m,r,_act(p,v,True,p.a_id),right)
    return _fix(p,k,m,l,c,left)


class _Epoch(NamedTuple):
    m:int
    w:int
    ticks:int
    job:Any
    post:Any
    left:int
    right:int
    heavy:bool


def _period(n,k):
    i=0
    w=1
    while w<=n:
        i+=1
        w*=_base(i,k)
    return i,w


def _period_next(n,k,m,w):
    if n>=w: return m+1,w*_base(m+1,k)
    u=w//_base(m,k)
    if n<u: return m-1,u
    return m,w


def _clock(p,k,m,w,l,v,r):
    assert v and m>=2 and m<=_total(l)<=6*(m+1) and m<=_total(r)<=6*(m+1)
    assert _size(l[0])+_size(r[0])<=m+1 or (l[1] is None and r[1] is None)
    heavy=any(not 3*m<=_total(ts)<=5*m for ts in (l,r))
    return _Epoch(m,w,0,_plan(p,k,m,l,v,r),p.a_id,0,0,heavy)


def _advance(p,e,dl,dr):
    t=e.ticks+1
    job=e.job
    # The certified budget finishes the shadow by ceil(7m/8).
    # After that there is enough time to pay down every recorded pop.
    limit=80 if e.heavy else 8
    for _ in range(limit):
        if isinstance(job,_Done): break
        job=job()
    l,r=e.left+dl,e.right+dr
    if isinstance(job,_Done):
        a,v,b=job.value
        for _ in range(min(8,l)):
            _,a=_uncons(p,a)
            l-=1
        for _ in range(min(8,r)):
            _,b=_uncons(p,b)
            r-=1
        job=_Done((a,v,b))
    if t>=(7*e.m+7)//8: assert isinstance(job,_Done)
    if t==e.m: assert l==r==0
    return _Epoch(e.m,e.w,t,job,e.post,l,r,e.heavy)


def _orient(p,d,f):
    return _image(p,d,True,p.a_id) if f else d


def _outer(p,l,v,r,f):
    return _orient(p,_sum(p,_sum(p,_fold(p,l),v.d),_orient(p,_fold(p,r),True)),f)


def _physical_range(p,l,c,r,i,j):
    a=_total(l)
    b=a+c.n
    d=None
    if i<a: d=_srange(p,l,i,min(j,a))
    if j>a and i<b: d=_sum(p,d,_range(p,c,max(0,i-a),min(j,b)-a))
    if j>b:
        n=b+_total(r)
        d=_sum(p,d,_orient(p,_srange(p,r,n-j,n-max(i,b)),True))
    return d


@dataclass(frozen=True, slots=True, eq=False)
class TideTree:
    """Direct core. No endpoint schedule. Use TideSeq for strict end bounds."""
    _am:Any
    k:int | Cap
    _c:Any

    @classmethod
    def _wrap(cls,p,k,c):
        return cls(p,k,c)

    @classmethod
    def from_list(cls,items,am,k=1):
        if type(k) is not Cap and (type(k) is not int or k<0): raise ValueError('integer k >= 0 or Cap required')
        return cls._wrap(am,k,_build(am,k,items))

    @classmethod
    def empty(cls,am,k=1): return cls.from_list([],am,k)

    def as_tree(self):
        if type(self) is TideTree: return self
        return TideTree(self._am,self.k,self._whole())

    def with_ends(self):
        if type(self) is TideSeq: return self
        return TideSeq._wrap(self._am,self.k,self._c)

    def _whole(self): return self._c
    def _new(self,c): return type(self)._wrap(self._am,self.k,c)
    def __len__(self): return self._c.n if self._c else 0

    def _same(self,x):
        if type(self)!=type(x) or self.k!=x.k or self._am is not x._am:
            raise ValueError('incompatible classes, parameters or policies')

    def __getitem__(self,i):
        if i<0: i+=len(self)
        if not 0<=i<len(self): raise IndexError(i)
        return _get(self._am,self._c,i)

    def dual_summary(self):
        return self._c.d if self._c else DualSummary(0,self._am.m_id,self._am.m_id)

    def measure_all(self): return self.dual_summary().fwd

    def query_range_dual(self,i,j):
        i,j=max(i,0),min(j,len(self))
        if i>=j: return DualSummary(0,self._am.m_id,self._am.m_id)
        if i==0 and j==len(self): return self.dual_summary()
        return _range(self._am,self._c,i,j)

    def query_range(self,i,j): return self.query_range_dual(i,j).fwd

    def _change(self,f,a): return self._new(_act(self._am,self._c,f,a))
    def reverse(self): return self._change(True,self._am.a_id)
    def apply_all(self,a): return self._change(False,a)

    def concat(self,x):
        self._same(x)
        if not len(self): return x
        if not len(x): return self
        return self._new(_cat(self._am,self.k,self._whole(),x._whole()))

    def split_at(self,i):
        if i<=0: return self._new(None),self
        if i>=len(self): return self,self._new(None)
        a,b=_split(self._am,self.k,self._whole(),i)
        return self._new(a),self._new(b)

    def _isolate(self,i,j):
        p,k=self._am,self.k
        a,t=_split(p,k,self._whole(),i)
        b,c=_split(p,k,t,j-i)
        return a,b,c

    def slice(self,i,j):
        i,j=max(i,0),min(j,len(self))
        if i>=j: return self._new(None)
        if i==0 and j==len(self): return self
        return self._new(self._isolate(i,j)[1])

    def replace(self,i,j,x):
        self._same(x)
        if not 0<=i<=j<=len(self): raise IndexError((i,j))
        a,_,c=self._isolate(i,j)
        return self._glue(a,x._whole(),c)

    def _glue(self,a,b,c):
        return self._new(_cat(self._am,self.k,_cat(self._am,self.k,a,b),c))

    def _edit(self,i,j,f,t):
        i,j=max(i,0),min(j,len(self))
        if i>=j: return self
        if i==0 and j==len(self): return self._change(f,t)
        a,b,c=self._isolate(i,j)
        return self._glue(a,_act(self._am,b,f,t),c)

    def reverse_range(self,i,j): return self._edit(i,j,True,self._am.a_id)
    def apply_range(self,i,j,tag): return self._edit(i,j,False,tag)
    def is_palindrome(self,i,j):
        d=self.query_range_dual(i,j)
        return d.fwd==d.rev
    def substring_equals(self,i,j,x,l,r):
        return j-i==r-l and self.query_range(i,j)==x.query_range(l,r)
    def equals_by_summary(self,x):
        return len(self)==len(x) and self.measure_all()==x.measure_all()

    def _end(self,right,pop,x):
        p,k,v=self._am,self.k,self._c
        if pop:
            if v is None: raise IndexError('empty')
            a,b=_split(p,k,v,v.n-1 if right else 1)
            return self._new(a if right else b),_get(p,b if right else a,0)
        u=_atom(p,x)
        return self._new(_cat(p,k,v,u) if right else _cat(p,k,u,v)),None

    def push_right(self,x): return self._end(True,False,x)[0]
    def push_left(self,x): return self._end(False,False,x)[0]
    def pop_right(self): return self._end(True,True,None)
    def pop_left(self):
        t,x=self._end(False,True,None)
        return x,t
    def to_list(self): return _values(self._am,self._c)


@dataclass(frozen=True, slots=True, eq=False)
class TideSeq(TideTree):
    """Two guarded stacks and a persistent, incremental rebalancing job."""
    _l:tuple=()
    _r:tuple=()
    _rev:bool=False
    _e:Any=None
    _d:Any=None

    @classmethod
    def _wrap(cls,p,k,c):
        if c is None or c.n<32: return cls(p,k,c)
        m,w=_period(c.n,k)
        left,rest=_split(p,k,c,4*m)
        body,right=_split(p,k,rest,rest.n-4*m)
        l=(_stack(p,left),None)
        r=(_stack(p,_act(p,right,True,p.a_id)),None)
        e=_clock(p,k,m,w,l,body,r)
        return cls(p,k,body,(None,)+l,(None,)+r,False,e,c.d)

    def _whole(self):
        if not self._e: return self._c
        p,k=self._am,self.k
        a=_build(p,k,_items(p,self._l))
        b=_build(p,k,reversed(_items(p,self._r)))
        return _act(p,_cat(p,k,_cat(p,k,a,self._c),b),self._rev,p.a_id)

    def __len__(self):
        return self._d.size if self._e else TideTree.__len__(self)

    def dual_summary(self):
        return self._d if self._e else TideTree.dual_summary(self)

    def __getitem__(self,i):
        if not self._e: return TideTree.__getitem__(self,i)
        if i<0: i+=len(self)
        if not 0<=i<len(self): raise IndexError(i)
        if self._rev: i=len(self)-1-i
        a=_total(self._l)
        if i<a: return _sat(self._am,self._l,i)
        if i<a+self._c.n: return _get(self._am,self._c,i-a)
        return _sat(self._am,self._r,len(self)-1-i)

    def query_range_dual(self,i,j):
        if not self._e: return TideTree.query_range_dual(self,i,j)
        i,j=max(0,i),min(j,len(self))
        p=self._am
        if i>=j: return DualSummary(0,p.m_id,p.m_id)
        if i==0 and j==len(self): return self._d
        if self._rev: i,j=len(self)-j,len(self)-i
        return _orient(p,_physical_range(p,self._l,self._c,self._r,i,j),self._rev)

    def _change(self,f,a):
        if not self._e: return TideTree._change(self,f,a)
        p,e=self._am,self._e
        left,right,c=self._l,self._r,self._c
        if a!=p.a_id:
            left=tuple(_mark(p,t,a) for t in left)
            right=tuple(_mark(p,t,a) for t in right)
            c=_act(p,c,False,a)
            e=e._replace(post=_prod(p,a,e.post))
        return TideSeq(p,self.k,c,left,right,self._rev^f,e,_image(p,self._d,f,a))

    def _end(self,right,pop,x):
        if not self._e: return TideTree._end(self,right,pop,x)
        p,k,c,l,r,f=self._am,self.k,self._c,self._l,self._r,self._rev
        side=right^f
        ts=r if side else l
        if pop:
            result,ts,old=_remove(p,ts)
        else:
            result,old=None,0
            ts=(_cons(p,x,ts[0]),ts[1],ts[2])
        if side: r=ts
        else: l=ts
        e=_advance(p,self._e,0 if side else old,old if side else 0)
        d=_outer(p,l,c,r,f)
        if e.ticks==e.m:
            a,v,b=e.job.value
            l=(l[0],_mark(p,a,e.post))
            r=(r[0],_mark(p,b,e.post))
            c=_act(p,v,False,e.post)
            if d.size<32:
                y=_items(p,l)+_values(p,c)+_items(p,r)[::-1]
                return self._new(_build(p,k,y[::-1] if f else y)),result
            m,w=_period_next(d.size,k,e.m,e.w)
            e=_clock(p,k,m,w,l,c,r)
            l,r=(None,)+l,(None,)+r
        return TideSeq(p,k,c,l,r,f,e,d),result

    def to_list(self):
        if not self._e: return TideTree.to_list(self)
        p=self._am
        a=_items(p,self._l)+_values(p,self._c)+_items(p,self._r)[::-1]
        return a[::-1] if self._rev else a
