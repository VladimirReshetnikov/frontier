"""Alternative profile. Adaptive weights, no capacity bound, no partial views."""
from __future__ import annotations
from dataclasses import dataclass
from slicejoin import _act, _page, _raw, _parts, _loc, _at, _measure, DualSummary


def weight(h,d):
    # A tiny local computation. No table indexed by total historical length.
    b=0
    for _ in range(h):
        b+=max(3,(b+d-2)//(d-1))
    return 1<<b


def pack(am,h,x,d):
    # One or two pages. No input child is opened.
    w=weight(h,d)
    total=sum(a.n for a in x)
    if total<4*w: return [_page(am,h,x)]
    assert total<5*w
    p=i=0
    while 2*(p+x[i].n)<=total:
        p+=x[i].n
        i+=1
    assert w<=p<4*w and w<=total-p<4*w
    return [_page(am,h,x[:i]),_page(am,h,x[i:])]


def seam(a,b,d):
    h,g=a.b.level,b.b.level
    if h==g:
        # Two regular siblings are already a legal result. Keep their
        # boundary even inside a descent. Rebalancing an almost-full pair
        # at a nearby child boundary could overflow its larger side.
        if min(a.n,b.n)>=weight(h,d): return [a,b]
        parts=_parts(a)+_parts(b)
    elif h>g:
        parts=_parts(a)
        parts.extend(seam(parts.pop(),b,d))
    else:
        parts=_parts(b)
        parts[:1]=seam(a,parts[0],d)
    return pack(a.b.am,max(h,g),parts,d)


def join(a,b,d):
    if not a or not b: return a or b
    h=max(a.b.level,b.b.level)
    am=a.b.am
    if a.b.level==b.b.level and min(a.n,b.n)>=weight(h,d):
        return _page(am,h+1,[a,b])
    out=seam(a,b,d)
    return out[0] if len(out)==1 else _page(am,h+1,out)


def forest(am,h,parts):
    if not parts: return None
    return parts[0] if len(parts)==1 else _page(am,h,parts)


def cut(v,i,d):
    if i==0: return None,v
    if i==v.n: return v,None
    b=v.b
    assert b.level>0 and 0<i<v.n
    j=_loc(b,v.n-i-1 if v.flip else i)
    x=_parts(v)
    if v.flip:
        j=len(x)-1-j
    p,q=cut(x[j],i-sum(a.n for a in x[:j]),d)
    return (join(forest(b.am,b.level,x[:j]),p,d),
            join(q,forest(b.am,b.level,x[j+1:]),d))


@dataclass(frozen=True,slots=True,eq=False)
class Ladder:
    _am:object
    _v:object=None
    d:int=3

    @classmethod
    def from_list(cls,items,am,d=3):
        if not isinstance(d,int) or d<2: raise ValueError('integer d >= 2 required')
        values=tuple(items)
        def build(i,j):
            if i==j: return None
            if i+1==j: return _raw(am,(values[i],))
            mid=(i+j)//2
            return join(build(i,mid),build(mid,j),d)
        return cls(am,build(0,len(values)),d)

    @classmethod
    def empty(cls,am,d=3):
        return cls.from_list([],am,d)

    def __len__(self): return self._v.n if self._v else 0

    def __getitem__(self,i):
        if i<0: i+=len(self)
        if not 0<=i<len(self): raise IndexError(i)
        return _at(self._v,i)

    def _new(self,v): return Ladder(self._am,v,self.d)

    def concat(self,right):
        if self.d!=right.d or self._am is not right._am: raise ValueError('incompatible')
        return self._new(join(self._v,right._v,self.d))

    def split_at(self,i):
        x,y=cut(self._v,max(0,min(i,len(self))),self.d)
        return self._new(x),self._new(y)

    def reverse(self): return self._new(_act(self._v,True,self._am.a_id))
    def apply_all(self,a): return self._new(_act(self._v,False,a))
    def dual_summary(self):
        return self._v.d if self._v else DualSummary(0,self._am.m_id,self._am.m_id)
    def measure_all(self): return self.dual_summary().fwd
    def query_range_dual(self,i,j):
        i,j=max(0,i),min(len(self),j)
        if i>=j: return DualSummary(0,self._am.m_id,self._am.m_id)
        return _measure(self._v,i,j)
    def query_range(self,i,j): return self.query_range_dual(i,j).fwd

    def _range(self,i,j,rev,a):
        i,j=max(i,0),min(j,len(self))
        if i>=j: return self
        x,t=self.split_at(i)
        y,z=t.split_at(j-i)
        return x.concat(y._new(_act(y._v,rev,a))).concat(z)
    def apply_range(self,i,j,a): return self._range(i,j,False,a)
    def reverse_range(self,i,j): return self._range(i,j,True,self._am.a_id)
    def push_left(self,x): return self._new(_raw(self._am,[x])).concat(self)
    def push_right(self,x): return self.concat(self._new(_raw(self._am,[x])))
    def pop_left(self): return self[0],self.split_at(1)[1]
    def pop_right(self): return self.split_at(len(self)-1)[0],self[-1]
    def slice(self,i,j):
        i,j=max(0,i),min(j,len(self))
        return self._new(None) if i>=j else self.split_at(j)[0].split_at(i)[1]
    def replace(self,i,j,x):
        if not 0<=i<=j<=len(self): raise IndexError((i,j))
        return self.slice(0,i).concat(x).concat(self.slice(j,len(self)))
    def is_palindrome(self,i,j):
        m=self.query_range_dual(i,j)
        return m.fwd==m.rev
    def substring_equals(self,i,j,other,l,r):
        return j-i==r-l and self.query_range(i,j)==other.query_range(l,r)
    def equals_by_summary(self,other):
        return len(self)==len(other) and self.measure_all()==other.measure_all()
    def to_list(self):
        out=[]
        def walk(v):
            if not v.b.level: out.append(_at(v,0))
            else:
                for child in _parts(v): walk(child)
        if self._v: walk(self._v)
        return out
