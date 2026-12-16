"""Extra fixed levels of SliceJoin for iterated-logarithm join bounds."""
from dataclasses import dataclass
import slicejoin as sj


@dataclass(frozen=True, slots=True)
class _SparseRank:
    """Rank of internal starts in [1,p]. Missing bins store just a count."""
    w: int
    bins: tuple

    def __getitem__(self,p):
        i,u=divmod(p,self.w*self.w)
        cell=self.bins[i]
        if isinstance(cell,int): return cell
        j,b=divmod(u,self.w)
        before,bits=cell[j]
        return before+(bits & ((2<<b)-1)).bit_count()


def _sparse(pref):
    n=pref[-1]
    w=n.bit_length()
    if len(pref)<=9: return ()
    size=w*w
    bins=[]
    k=1
    for lo in range(0,n,size):
        # k is the index of the first uncounted start, or the sentinel.
        if k+1==len(pref) or pref[k]>=lo+size:
            bins.append(k-1)
            continue
        masks=[0]*w
        count=k-1
        while k+1<len(pref) and pref[k]<lo+size:
            j,b=divmod(pref[k]-lo,w)
            masks[j]|=1<<b
            k+=1
        counts=[]
        for x in masks:
            counts.append((count,x))
            count+=x.bit_count()
        bins.append(tuple(counts))
    # Reuse _loc's stride-one interface. The answer is already exact.
    return (1,_SparseRank(w,tuple(bins)),None)


def _upper(am,level,parts):
    pref=[0]
    for x in parts: pref.append(pref[-1]+x.n)
    return sj._make(am,level,tuple(parts),tuple(x.d for x in parts),
                    pref[-1],tuple(pref),_sparse(pref))


def quota3(j):
    den=(j+1)**3
    return max(8,((1<<j)+den-1)//den)


def _sweep(x,left,m,budget,limit):
    if len(x)<2: return
    done=[]
    cur=x.pop()
    pos=cur.n
    while x and pos<m and budget:
        z=x.pop()
        pos+=z.n
        if z.n+cur.n<=limit:
            cur=_join(z,cur) if left else _join(cur,z)
            budget-=1
        else:
            done.append(cur)
            cur=z
    x.append(cur)
    x.extend(reversed(done))


def _join(a,b):
    if not a or not b: return a or b
    lev=a.b.level
    assert lev==b.b.level
    if lev<=2: return sj._cat(a,b)
    x,y=sj._parts(a),sj._parts(b)
    y.reverse()
    for j in range(4,(a.n+b.n-1).bit_length()+1):
        k=quota3(j)
        if len(x)+len(y)-1<=k: break
        m=1<<j
        if sj._near(x,m)+sj._near(y,m)+1<=k: continue
        budget=2*quota3(j-1)+1-k
        limit=(4*m+k-1)//k
        _sweep(x,True,m,budget,limit)
        _sweep(y,False,m,budget,limit)
    x.extend(reversed(y))
    return _upper(a.b.am,lev,x)


@dataclass(frozen=True, slots=True, eq=False)
class DeepJoin(sj.SliceJoin):
    depth: int=3

    @classmethod
    def empty(cls,am,depth=3):
        return cls.from_list([],am,depth)

    @classmethod
    def from_list(cls,items,am,depth=3):
        if type(depth) is not int or depth<3: raise ValueError('integer depth >= 3 required')
        v=sj.SliceJoin.from_list(items,am)._v
        if v:
            for h in range(3,depth+1): v=_upper(am,h,[v])
        return cls(am,v,depth)

    def _new(self,v): return DeepJoin(self._am,v,self.depth)
    def reverse(self): return self._new(sj._act(self._v,True,self._am.a_id))
    def apply_all(self,a): return self._new(sj._act(self._v,False,a))

    def slice(self,i,j):
        i,j=max(0,i),min(len(self),j)
        return self._new(None if i>=j else sj._slice(self._v,i,j))

    def concat(self,right):
        if not isinstance(right,DeepJoin) or self.depth!=right.depth or self._am is not right._am:
            raise ValueError('different depth or policy')
        return self._new(_join(self._v,right._v))

    def push_left(self,x):
        return self.from_list([x],self._am,self.depth).concat(self)

    def push_right(self,x):
        return self.concat(self.from_list([x],self._am,self.depth))

    def compact(self):
        return self.from_list(self.to_list(),self._am,self.depth)
