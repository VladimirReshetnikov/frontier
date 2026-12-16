"""Construct and independently count ordinal sums. Standard Python 3.10+.

Run 'python3 spectrum.py N K' to construct N summands yielding K distinct
sums. Output lists give coefficients of descending consecutive powers of
omega, finishing at the constant term. Zero coefficients are retained.
The theorem guarantees the classification for N >= 125. Run without
arguments to reproduce the finite certificates and example tests.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import gcd, prod
from random import Random
import json
import sys


def b(k):
    return 1 + k * 2**(k-1)


def profile(n):
    r = (n-1) % 5
    extra = [6]*r if r < 4 else [4]
    m = (n-1-sum(extra))//5
    assert m >= 0
    return m, extra


def maximum(n):
    m, extra = profile(n)
    return 81**m * prod(map(b, extra))


def split(d, x, y, cap=None):
    for a in range(min(y, d//x + 1)):
        if (d-a*x) % y == 0:
            c = (d-a*x)//y
            if cap is None or max(a, c) <= cap:
                return a, c
    return None


def gaps(n):
    x = 4 if n % 5 == 0 else 8
    return [i for i in range(56) if split(i, x, x+1) is None]


def sums(w):
    s = [0]
    for v in w:
        s += [x+v for x in s]
    return s


def labels(w):
    return [{s for mask,s in enumerate(sums(w)) if (mask >> i) & 1}
            for i in range(len(w))]


@lru_cache(None)
def digits():
    # d -> (weights, first subset mask, second subset mask).
    result = {}
    for w in combinations(range(1,19),5):
        s = sums(w)
        inv = {v:k for k,v in enumerate(s)}
        if len(inv) < 32:
            continue
        counts = {sum((i & inv.get(v+shift, 0)).bit_count()
                      for i,v in enumerate(s)): mask
                  for mask,shift in enumerate(s) if mask}
        for x,i in counts.items():
            for y,j in counts.items():
                result.setdefault(8*x+9*y,(w,i,j))
    return result


# (weights, marked pairs), zero-based indices
wide = {
    34: ((1,1,1,1,3), ((3,4),(1,2))),
    38: ((1,1,1,1,4), ((3,4),(1,2))),
    42: ((1,1,1,2,4), ((2,3),(0,1))),
    46: ((1,1,1,3,4), ((3,4),(1,2))),
    50: ((1,1,1,4,6), ((3,4),(1,2))),
    54: ((1,1,2,3,5), ((0,2),(3,4))),
    60: ((1,1,2,5,7), ((3,4),(1,2))),
    66: ((1,1,3,5,9), ((3,4),(0,1))),
    73: ((1,2,3,5,11), ((2,4),(0,3))),
    81: ((1,2,4,8,15), ((1,2),(3,4))),
}


def special(k):
    return tuple([1 << i for i in range(k-1)] + [2**(k-1)-1]), ((0,1),(2,k-1))


def costs(w,pairs):
    a = labels(w)
    return tuple(len(a[i]&a[j]) for i,j in pairs)


def bit(mask):
    return (mask & -mask).bit_length()-1


class Stack:
    # Each stack holds a lower profile. query(d) returns a tail p for J(p)=d.
    def __init__(self,w,r,below=None,double=False):
        self.w, self.r, self.below = tuple(w), tuple(r), below
        self.T = sum(w)
        self.depth = 1 if below is None else 1 + below.depth
        self.double = double
        self.H = 1 if below is None else below.H*(2 if double else 1)
        assert len(set(r)) == len(w)

    def zero(self):
        return (0,)*self.depth

    def query(self,d):
        assert 0 <= d <= self.H
        if self.below is None:
            return self.r[0] if d else (0,)
        if self.double and d > self.below.H:
            return (2*self.below.T,) + self.below.query(d-self.below.H)
        return (max(self.r)[0]+self.below.T,) + self.below.query(d)

    def columns(self):
        return [(self.w,self.r)] + (self.below.columns() if self.below else [])


def isolated(w, below=None, reserve=()):
    # Two endpoints at T and 3T for doubling. Queried marks stay isolated.
    if below is None:
        return Stack(w,[(j+1,) for j in range(len(w))])
    free = [j for j in range(len(w)) if j not in reserve]
    assert len(free)>=2
    t = below.T
    tails = [((7+4*j)*t,)+below.zero() for j in range(len(w))]
    tails[free[0]] = (t,)+below.zero()
    tails[free[1]] = (3*t,)+below.query(below.H)
    return Stack(w,tails,below,True)


def separated(sizes):
    below = None
    for k in reversed(sizes):
        below = isolated([2**j for j in range(k)], below)
    return below


def shifts(stack,masks,rem):
    # Realize the two restricted intersection queries on a separated level.
    result = []
    for mask,p in zip(masks,rem):
        j = bit(mask)
        if stack.below is None:
            result.append(stack.r[j] if p else (0,))
        else:
            delta = sums(stack.below.w)[p[0]]
            result.append((stack.r[j][0]+delta,) + p[1])
    return result


def near(s,w,masks,d):
    # Recursive two-query lemma on s five-blocks, with specified top weights.
    if s == 1:
        a = isolated(w)
        e = {0:(0,0),8:(1,0),9:(0,1),17:(1,1)}[d]
        return a,shifts(a,masks,e)
    scale = 81**(s-2)
    for c,(ww,i,j) in digits().items():
        r = d-c*scale
        if (r in (0,8,9,17) if s==2 else 56<=r<=9*scale):
            below,ps = near(s-1,ww,(i,j),r)
            a = isolated(w,below,set(map(bit,masks)))
            return a, shifts(a,masks,[(i,ps[0]),(j,ps[1])])
    raise AssertionError((s,d))


def paired(w,pairs,below,ps,ds=None):
    t = below.T
    tails = [((12+4*j)*t,)+below.zero() for j in range(len(w))]
    for h,((i,j),p) in enumerate(zip(pairs,ps)):
        lo = (1+4*h)*t
        tails[i] = (lo,) + below.zero()
        tails[j] = (lo+(t if ds is None else ds[h]),) + p
    return Stack(w,tails,below)


def loss(config,below,d):
    w,pairs = config
    a,c = split(d,*costs(w,pairs),below.H)
    return paired(w,pairs,below,[below.query(a),below.query(c)])


def thin(m,k):
    # S in [(728/729)*81^m, 81^m - 56]
    a,ps = near(m-1,(1,2,4,8,16),(31,31),81**m-k)
    return paired(*special(5),a,ps)


def bridge(m,k):
    # S in [(8/9)*81^m, 81^m - 56]
    if k >= 728*81**m//729:
        return thin(m,k)
    for e,(w,i,j) in digits().items():
        if e > 729:
            continue
        f = 6561-e
        s = (k+56+f-1)//f
        if not (728*81**(m-2)//729 <= s <= 81**(m-2)-56):
            continue
        below = thin(m-2,s)
        a = isolated(w,below,{bit(i),bit(j)})
        x,y = split(f*s-k,8,9,below.H)
        ps = shifts(a,(i,j),[(31,below.query(x)),(31,below.query(y))])
        return paired(*special(5),a,ps,[sums(w)[i],sums(w)[j]])
    raise AssertionError((m,k))


def fifths(m,k):
    if k>=8*81**m//9:
        return bridge(m,k)
    for f,cfg in wide.items():
        s = (k+200+f-1)//f
        if 8*81**(m-1)//9 <= s <= 81**(m-1)-56:
            return loss(cfg,bridge(m-1,s),f*s-k)
    raise AssertionError((m,k))


def high(m,ex,k):
    size = 81**m*prod(map(b,ex))
    d = size-k
    if d<=120000:
        # Use one special first block whenever the deficit fits its range.
        h = 4 if ex==[4] else 5
        rest = ([5]*m+ex).copy()
        rest.remove(h)
        a = separated(rest)
        if split(d,*costs(*special(h)),a.H) is not None:
            return loss(special(h),a,d)
    if not ex:
        return fifths(m,k)
    h = ex[-1]
    f = b(h)
    s = (k+240+f-1)//f
    return loss(special(h),high(m,ex[:-1],s),f*s-k)


def emit(tops,stack):
    result = [(1,)+p for p in tops]
    for step,(w,rs) in enumerate(stack.columns(),1):
        result.extend((0,)*step+(x,)+p for x,p in zip(w,rs))
    return result


def lower(n,k):
    if k<=n:
        return [(1,j%k) for j in range(n)]
    for ell in range(1,n):
        p,t = n-ell,2**ell
        if not t+p-1<=k<=p*t:
            continue
        if ell==1:
            vals = [0]
            for j in range(p-1):
                vals.append(vals[-1]+1+(j<k-p-1))
            return [(1,x) for x in vals]+[(0,1)]
        q,r = divmod(k-t-(p-1),t-1)
        tops = [(0,)*(ell-1)+(j,) for j in range(p-q-int(r!=0))]
        if r:
            tops.append(tuple(map(int,format(r+1,'0%db'%ell))))
        tops.extend((4+3*j,)+(0,)*(ell-1) for j in range(q))
        return [(1,)+a for a in tops]+[(0,)*(j+1)+(1,)+(0,)*(ell-1-j)
                                      for j in range(ell)]
    raise AssertionError((n,k))


def make(n,k):
    if n<125:
        raise ValueError('the proved range starts at n=125')
    if not 1<=k<=maximum(n) or maximum(n)-k in gaps(n):
        raise ValueError('unattainable')
    if k<=2**(n-1):
        return lower(n,k)
    for i in range(n,93,-1):
        p = n-i+1
        s = (k+p-1)//p
        if 100*s<38*maximum(i) or s>maximum(i):
            continue
        if p==1 and maximum(i)-s<56:
            a = high(*profile(i),s)
            return emit([(0,)+a.zero()],a)
        if s>maximum(i)-56:
            continue
        a = high(*profile(i),s)
        rem = p*s-k
        tops = []
        for j in range(p//2):
            lo = (4*j+1)*a.T
            x = min(2,rem)
            rem -= x
            tops.extend([(lo,)+a.zero(),(lo+a.T,)+a.query(x)])
        if p%2:
            tops.append((4*p*a.T,)+a.zero())
        assert rem==0
        return emit(tops,a)
    raise AssertionError((n,k))


def count(rows,distinct=True):
    """Count using sets of possible suffixes at each output prefix.
    This does not use the overlap coefficients or the target value.
    """
    size = len(rows[0])
    groups = [[] for _ in range(size)]
    for row in rows:
        assert len(row)==size and all(isinstance(x,int) and x>=0 for x in row)
        i = next(i for i,x in enumerate(row) if x)
        groups[i].append(row[i:])
    if distinct:
        for group in groups:
            assert len({row[1:] for row in group}) == len(group)
    transitions = {}
    for i,group in enumerate(groups[1:],1):
        d = defaultdict(set)
        for j,values in enumerate(labels([row[0] for row in group])):
            for val in values:
                d[val].add(group[j][1:])
        transitions[i]=d

    @lru_cache(None)
    def visit(i,tails):
        if i==size:
            return 1
        nxt = defaultdict(set)
        for r in tails:
            nxt[r[0]].add(r[1:])
            for val,rs in transitions[i].items():
                nxt[r[0]+val].update(rs)
        return sum(visit(i+1,frozenset(rs)) for rs in nxt.values())
    return visit(1,frozenset(row[1:] for row in groups[0]))


def certify():
    assert all(1000**5*b(k)**5 < 960**5*81**k for k in (1,2,3,7))
    for k,lo,hi in [(4,981,982),(6,989,990)]:
        assert lo**5*81**k < 1000**5*b(k)**5 < hi**5*81**k
    for r in range(94,99):
        assert 2*maximum(r)<maximum(r+1)<5*maximum(r)//2
    assert 32*maximum(94)<2**124
    print('gaps for 0 mod 5:',gaps(125))
    print('gaps otherwise:',gaps(126))
    D = sorted(x for x in digits() if x<=729)
    assert D[0]==0 and D[-1]==729
    assert set(range(56,730))<={x+y for x in D for y in (0,8,9,17)}
    gaps8 = [(x,y) for x,y in zip(D,D[1:]) if y-x==8]
    assert gaps8==[(0,8)]
    assert all(y-x<=8 and 729*(y-x)<6561-x for x,y in zip(D,D[1:]))
    print('digits in [0,729]:',len(D),'gaps of 8:',gaps8)
    for f in range(5832,6562):
        # Check endpoint of the uniform bound using the small first residue.
        assert split(f+55,8,9,1024) is not None
    for d in range(56,6617):
        assert split(d,8,9,1024) is not None
    print('capacities, weights, costs')
    for f,c in wide.items():
        w,pairs=c
        assert len(set(sum(pairs,())))==4
        assert 1+sum(map(len,labels(w)))==f
        x,y = costs(*c)
        assert gcd(x,y)==1 and (x-1)*(y-1)<=200
        assert all(split(d,x,y,1024) is not None for d in range(200,200+f))
        print(f,w,(x,y))
    assert all(9*f>8*g for f,g in zip(list(wide),list(wide)[1:]))
    # Verify sizes and extremes with the independent prefix-counting recursion.
    rng = Random(260512)
    tests = 0
    for n in (125,126,127,128,129,151):
        M=maximum(n)
        targets = [M-i for i in range(56) if i not in gaps(n)]
        targets += [M-i for i in (56,57,240,5000,120001,M//729,M//728)]
        targets += [M*j//100 for j in (17,37,39,44,49,51,59,65,77,85,91,99)]
        targets += [1,n-1,n,n+1,2**(n-1)-1,2**(n-1),2**(n-1)+1]
        targets += [rng.randrange(1, M-55) for i in range(14)]
        for k in targets:
            rows = make(n,k)
            assert len(rows)==n and count(rows,k>=n)==k,(n,k)
            tests += 1
        print('n =',n,'passed',len(targets),'recounts',flush=True)
    for n in range(2,12):
        for k in range(1,2**(n-1)+1):
            assert count(lower(n,k),k>=n)==k
            tests += 1
    print('independent recounts passed:',tests)


if __name__=='__main__':
    if not __debug__:
        sys.exit('Run without -O so that checks are enabled.')
    if len(sys.argv)==1:
        certify()
    else:
        n,k=map(int,sys.argv[1:])
        sys.setrecursionlimit(max(sys.getrecursionlimit(),10*n+500))
        rows=make(n,k)
        assert len(rows)==n and count(rows,k>=n)==k
        print(json.dumps(rows))
