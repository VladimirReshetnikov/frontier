"""SliceJoin. Immutable sequences with a hereditary bound on local cuts.

Public algebra names follow DirectSparseDeque. Half-open intervals, inclusive
Python-style negative indices for indexed reads. Values and policies should
be immutable. Storing a slice can keep an entire old table alive.
"""
from __future__ import annotations
from dataclasses import dataclass
from typing import Any, Callable


@dataclass(frozen=True, slots=True)
class DualSummary:
    size: int
    fwd: Any
    rev: Any


@dataclass(frozen=True, slots=True)
class ActedMonoid:
    m_id: Any
    m_combine: Callable
    m_elem: Callable
    a_id: Any
    a_compose: Callable  # newer, older
    a_apply_elem: Callable
    a_apply_summary: Callable  # action, length, measure


def make_affine_sum_monoid():
    return ActedMonoid(0, lambda x,y:x+y, lambda x:x, (1,0),
                       lambda u,v:(u[0]*v[0],u[0]*v[1]+u[1]),
                       lambda u,x:u[0]*x+u[1],
                       lambda u,n,s:u[0]*s+u[1]*n)


def make_fingerprint_monoid(base=911382323, prime=(1<<61)-1):
    """A deterministic fingerprint, never a proof of sequence equality."""
    def cat(x,y):
        return ((x[0]*y[1]+y[0])%prime,x[1]*y[1]%prime)
    return ActedMonoid((0,1),cat,lambda x:((x+1)%prime,base%prime),
                       None,lambda a,b:None,lambda a,x:x,lambda a,n,s:s)


def _sum(am,x,y):
    if not x.size: return y
    if not y.size: return x
    return DualSummary(x.size+y.size, am.m_combine(x.fwd,y.fwd),
                       am.m_combine(y.rev,x.rev))


def _image(am,d,rev,a):
    p,q=(d.rev,d.fwd) if rev else (d.fwd,d.rev)
    if a!=am.a_id:
        p=am.a_apply_summary(a,d.size,p)
        q=am.a_apply_summary(a,d.size,q)
    return DualSummary(d.size,p,q)


def _tables(am,items):
    """Each row holds products ending or starting at aligned midpoints."""
    n=len(items)
    rows=[]
    for level in range((n-1).bit_length()):
        width=1<<level
        row=list(items)
        for mid in range(width,n,width*2):
            for i in range(mid-2,mid-width-1,-1):
                row[i]=_sum(am,items[i],row[i+1])
            for i in range(mid+1,min(n,mid+width)):
                row[i]=_sum(am,row[i-1],items[i])
        rows.append(tuple(row))
    return tuple(rows)


def _dst(b,i,j):
    if i+1==j: return b.items[i]
    a=b.rows[(i^(j-1)).bit_length()-1]
    return _sum(b.am,a[i],a[j-1])


@dataclass(frozen=True, slots=True, eq=False)
class _Block:
    am: Any
    level: int                 # 0 raw, 1 inner, 2 outer
    n: int
    data: tuple
    items: tuple
    rows: tuple
    pref: tuple
    route: tuple


@dataclass(frozen=True, slots=True, eq=False)
class _View:
    b: _Block
    start: int                 # always physical
    n: int
    flip: bool
    tag: Any
    d: DualSummary             # current, logical


def _raw(am,xs):
    a=tuple(xs)
    summaries=[]
    for x in a:
        m=am.m_elem(x)
        summaries.append(DualSummary(1,m,m))
    return _make(am,0,a,tuple(summaries),len(a),(),())


def _make(am,level,data,items,n,pref,route):
    b=_Block(am,level,n,data,items,_tables(am,items),pref,route)
    return _View(b,0,n,False,am.a_id,_dst(b,0,len(data)))


def _route(pref):
    """Choose a tiny scan, a stride directory or packed cut ranks."""
    k=len(pref)-1
    if k<=8: return ()
    n=pref[-1]
    w=max(1,n.bit_length())
    stride=min(pref[j+1]-pref[j] for j in range(k))
    if stride>=w:
        slots=[]
        j=0
        for p in range(0,n,stride):
            while p>=pref[j+1]: j+=1
            slots.append(j)
        return (stride,tuple(slots),None)
    # Bit at position p means a new piece starts at p (except p=0).
    masks=[0]*((n+w-1)//w)
    for p in pref[1:-1]:
        masks[p//w] |= 1<<(p%w)
    rank=[]
    r=0
    for bits in masks:
        rank.append(r)
        r+=bits.bit_count()
    return (-w,tuple(rank),tuple(masks))


def _page(am,level,parts):
    parts=tuple(parts)
    pref=[0]
    for v in parts:
        pref.append(pref[-1]+v.n)
    return _make(am,level,parts,tuple(v.d for v in parts),pref[-1],
                 tuple(pref),_route(pref))


def _loc(b,p):
    if not b.route:
        i=0
        while p>=b.pref[i+1]: i+=1
        return i
    width,rank,masks=b.route
    if width>0:
        i=rank[p//width]
        return i+(p>=b.pref[i+1])
    x,y=divmod(p,-width)
    return rank[x]+(masks[x]&((2<<y)-1)).bit_count()


def _at(v,i):
    b=v.b
    p=v.start+(v.n-1-i if v.flip else i)
    if b.level==0:
        x=b.data[p]
    else:
        j=_loc(b,p)
        x=_at(b.data[j],p-b.pref[j])
    return x if v.tag==b.am.a_id else b.am.a_apply_elem(v.tag,x)


def _measure(v,i,j):
    if i==0 and j==v.n: return v.d
    a,b=(v.n-j,v.n-i) if v.flip else (i,j)
    d=_physical(v.b,v.start+a,v.start+b)
    return _image(v.b.am,d,v.flip,v.tag) if v.flip or v.tag!=v.b.am.a_id else d


def _physical(b,i,j):
    if b.level==0: return _dst(b,i,j)
    x,y=_loc(b,i),_loc(b,j-1)
    if x==y:
        return _measure(b.data[x],i-b.pref[x],j-b.pref[x])
    p=_measure(b.data[x],i-b.pref[x],b.data[x].n)
    q=_measure(b.data[y],0,j-b.pref[y])
    if x+1<y: p=_sum(b.am,p,_dst(b,x+1,y))
    return _sum(b.am,p,q)


def _slice(v,i,j):
    if i==j: return None
    if i==0 and j==v.n: return v
    s=v.start+(v.n-j if v.flip else i)
    return _View(v.b,s,j-i,v.flip,v.tag,_measure(v,i,j))


def _act(v,rev,tag):
    if v is None: return None
    am=v.b.am
    if not rev and tag==am.a_id: return v
    a=v.tag if tag==am.a_id else am.a_compose(tag,v.tag)
    return _View(v.b,v.start,v.n,v.flip^rev,a,_image(am,v.d,rev,tag))


def _parts(v):
    """Expose only immediate children intersecting the physical slice."""
    b=v.b
    s,e=v.start,v.start+v.n
    l,r=_loc(b,s),_loc(b,e-1)
    out=[]
    for j in range(l,r+1):
        lo=max(s,b.pref[j])-b.pref[j]
        hi=min(e,b.pref[j+1])-b.pref[j]
        out.append(_act(_slice(b.data[j],lo,hi),v.flip,v.tag))
    if v.flip: out.reverse()
    return out


def quota(j):
    den=(j+1)**2
    return max(8,((1<<j)+den-1)//den)


def _near(stack,m):
    # Stack runs from the far end to the join. Count old cuts at
    # distance strictly less than m from the join, on this side only.
    r=0
    for k in range(len(stack)-1,0,-1):
        r+=stack[k].n
        if r>=m: return len(stack)-1-k
    return len(stack)-1


def _thin(stack,left,m,budget,limit):
    """Greedily erase up to budget boundaries in order of distance."""
    if len(stack)<2: return
    seen=[]
    cur=stack.pop()
    pos=cur.n
    while stack and pos<m and budget:
        nxt=stack.pop()
        pos+=nxt.n
        if cur.n+nxt.n<=limit:
            cur=_cat(nxt,cur) if left else _cat(cur,nxt)
            budget-=1
        else:
            seen.append(cur)
            cur=nxt
    stack.append(cur)
    stack.extend(reversed(seen))


def _cat(a,b):
    if a is None: return b
    if b is None: return a
    am=a.b.am
    lev=a.b.level
    assert lev==b.b.level
    if not lev:
        return _raw(am,[_at(a,i) for i in range(a.n)]+[_at(b,i) for i in range(b.n)])
    x,y=_parts(a),_parts(b)
    y.reverse()
    for j in range(4,(a.n+b.n-1).bit_length()+1):
        k=quota(j)
        if len(x)+len(y)-1<=k: break
        m=1<<j
        if _near(x,m)+_near(y,m)+1<=k: continue
        budget=max(0,2*quota(j-1)+1-k)
        limit=(4*m+k-1)//k
        _thin(x,True,m,budget,limit)
        _thin(y,False,m,budget,limit)
    x.extend(reversed(y))
    return _page(am,lev,x)


@dataclass(frozen=True, slots=True, eq=False)
class SliceJoin:
    """Immutable handle. Join operands must share a policy object."""
    _am: Any
    _v: _View|None

    @classmethod
    def empty(cls,am):
        return cls(am,None)

    @classmethod
    def from_list(cls,items,am):
        xs=tuple(items)
        n=len(xs)
        if not n: return cls.empty(am)
        span=((n-1).bit_length()+1)**2
        slabs=[_raw(am,xs[i:i+span]) for i in range(0,n,span)]
        return cls(am,_page(am,2,[_page(am,1,slabs)]))

    def __len__(self):
        return self._v.n if self._v else 0

    def chunk_count(self):
        """Count visible outer pieces."""
        v=self._v
        if v is None: return 0
        return 1+_loc(v.b,v.start+v.n-1)-_loc(v.b,v.start)

    def __getitem__(self,i):
        if i<0: i+=len(self)
        if not 0<=i<len(self): raise IndexError(i)
        return _at(self._v,i)

    def dual_summary(self):
        return self._v.d if self._v else DualSummary(0,self._am.m_id,self._am.m_id)

    def measure_all(self):
        return self.dual_summary().fwd

    def query_range_dual(self,i,j):
        i,j=max(0,i),min(j,len(self))
        if i>=j: return DualSummary(0,self._am.m_id,self._am.m_id)
        return _measure(self._v,i,j)

    def query_range(self,i,j):
        return self.query_range_dual(i,j).fwd

    def reverse(self):
        return SliceJoin(self._am,_act(self._v,True,self._am.a_id))

    def apply_all(self,act):
        return SliceJoin(self._am,_act(self._v,False,act))

    def slice(self,i,j):
        i,j=max(0,i),min(j,len(self))
        return SliceJoin(self._am,None if i>=j else _slice(self._v,i,j))

    def split_at(self,i):
        return self.slice(0,i),self.slice(i,len(self))

    def concat(self,right):
        if type(self) is not type(right) or self._am is not right._am: raise ValueError('different family or policy')
        return SliceJoin(self._am,_cat(self._v,right._v))

    def push_left(self,x):
        return SliceJoin.from_list([x],self._am).concat(self)

    def push_right(self,x):
        return self.concat(SliceJoin.from_list([x],self._am))

    def pop_left(self):
        return self[0],self.slice(1,len(self))

    def pop_right(self):
        return self.slice(0,len(self)-1),self[-1]

    def apply_range(self,i,j,act):
        i,j=max(i,0),min(j,len(self))
        if i>=j or act==self._am.a_id: return self
        x,r=self.split_at(i)
        y,z=r.split_at(j-i)
        return x.concat(y.apply_all(act)).concat(z)

    def reverse_range(self,i,j):
        i,j=max(i,0),min(j,len(self))
        if j-i<2: return self
        x,r=self.split_at(i)
        y,z=r.split_at(j-i)
        return x.concat(y.reverse()).concat(z)

    def replace(self,i,j,other):
        if not 0<=i<=j<=len(self): raise IndexError((i,j))
        return self.slice(0,i).concat(other).concat(self.slice(j,len(self)))

    def equals_by_summary(self,other):
        return len(self)==len(other) and self.measure_all()==other.measure_all()

    def substring_equals(self,i,j,other,l,r):
        return j-i==r-l and self.query_range(i,j)==other.query_range(l,r)

    def is_palindrome(self,i,j):
        d=self.query_range_dual(i,j)
        return d.fwd==d.rev

    def to_list(self):
        return [_at(self._v,i) for i in range(len(self))]

    def compact(self):
        """Explicitly sever references to discarded positions."""
        return SliceJoin.from_list(self.to_list(),self._am)
