"""RankSort: a branching sequence with range sorting and exact statistics.

Nonnegative integer keys in [0, 2**bits), nonempty fixed length. Half-open
ranges, zero-based positions and ranks. Python 3.10+. All *retained* data is
immutable. Dictionaries and lists are local to one evaluation or work unit.
"""
from __future__ import annotations
from dataclasses import dataclass, replace
from math import isqrt

def cell(cls):
    return dataclass(frozen=True, eq=False, slots=True)(cls)

def sat(x, a, b):
    return min(max(x, a), b)

# A sparse value trie. The root of each snapshot prefix is held in a
# second persistent tree indexed by prefix length.
@cell
class Bin:
    n: int
    s: int
    l: Bin | None = None
    r: Bin | None = None

def num(t):
    return t.n if t else 0

def mass(t):
    return t.s if t else 0

def inc(t, w, x, d=1):
    a, b = (t.l, t.r) if t else (None, None)
    if w:
        if x & (1 << (w - 1)):
            b = inc(b, w-1, x, d)
        else:
            a = inc(a, w-1, x, d)
    return Bin(num(t)+d, mass(t)+d*x, a, b)

def below(p, q, w, z):
    """Count and sum of keys < z in the multiset p minus q."""
    if z <= 0:
        return 0, 0
    if z >= 1 << w:
        return num(p)-num(q), mass(p)-mass(q)
    c = s = 0
    for i in range(w-1, -1, -1):
        if p is q:
            break
        if z >> i & 1:
            c += num(p.l) - num(q.l if q else None)
            s += mass(p.l) - mass(q.l if q else None)
            p, q = p.r, q.r if q else None
        else:
            p, q = p.l, q.l if q else None
    return c, s

def kth(p, q, w, k):
    assert 0 <= k < num(p)-num(q)
    x = 0
    for i in range(w-1, -1, -1):
        a = num(p.l) - num(q.l if q else None)
        if k < a:
            p, q = p.l, q.l if q else None
        else:
            k -= a
            x |= 1 << i
            p, q = p.r, q.r if q else None
    return x

def put(t, w, k, value):
    if w == 0:
        return value
    a, b = t if t else (None, None)
    if k >> (w-1) & 1:
        return a, put(b, w-1, k, value)
    return put(a, w-1, k, value), b

@cell
class Index:
    bits: int
    depth: int
    size: int = 0
    root: tuple | None = None
    last: Bin | None = None

    def append(self, x):
        t = inc(self.last, self.bits, x)
        j = self.size + 1
        return Index(self.bits, self.depth, j, put(self.root, self.depth, j, t), t)

    def at(self, k):
        if not k:
            return None
        t = self.root
        for i in range(self.depth-1, -1, -1):
            t = t[(k >> i) & 1]
        return t

    def value(self, i):
        return kth(self.at(i+1), self.at(i), self.bits, 0)

# A circuit represents a bag, with cached count and total. Cut gates take
# the bottom or top ranks. Their payload is the largest key on the low side.
@cell
class Gate:
    op: str
    n: int
    s: int
    x: Gate | None = None
    y: Gate | None = None
    data: object = None

def order(roots):
    """Iterative postorder over distinct nodes. Deep edit chains are legal."""
    out, done = [], set()
    stack = list(roots)
    while stack:
        h = stack[-1]
        if h in done:
            stack.pop()
        elif h.x and h.x not in done:
            stack.append(h.x)
        elif h.y and h.y not in done:
            stack.append(h.y)
        else:
            out.append(stack.pop())
            done.add(h)
    return out

def eval_all(nodes, z):
    d = {}
    for h in nodes:
        t = h.op
        if t == 'base':
            p, q, w = h.data
            r = below(p, q, w, z)
        elif t == 'const':
            r = (h.n, h.s) if h.data < z else (0, 0)
        elif t == 'plus':
            a, b = d[h.x]
            c, e = d[h.y]
            r = a+c, b+e
        elif t == 'low':
            r = d[h.x] if z <= h.data else (h.n, h.s)
        elif t == 'high':
            a, b = d[h.x]
            r = (0, 0) if z <= h.data else (a-h.x.n+h.n, b-h.x.s+h.s)
        else:
            assert t == 'clip'
            lo, hi, gain = h.data
            a, b = d[h.x]
            r = (0, 0) if z <= lo else (h.n, h.s) if z > hi else (a, b+gain)
        d[h] = r
    return d

def select(h, w, k):
    """Return key of rank k and sum of the first k keys in ascending order."""
    nodes = order([h])
    l, r = 0, 1 << w
    while r-l > 1:
        mid = (l+r)//2
        if eval_all(nodes, mid)[h][0] > k:
            r = mid
        else:
            l = mid
    c, s = eval_all(nodes, l)[h]
    return l, s+(k-c)*l

def cut(h, w, k):
    v, s = select(h, w, k-1)
    return Gate('low', k, s+v, h, data=v), Gate('high', h.n-k, h.s-s-v, h, data=v)

def capped(h, a, b):
    if a == b:
        return Gate('const', h.n, a*h.n, data=a)
    nodes = order([h])
    c, s = eval_all(nodes, a)[h]
    d, t = eval_all(nodes, b+1)[h]
    return Gate('clip', h.n, t+c*a-s+(h.n-d)*b, h, data=(a, b, c*a-s))

# Full binary AVL rope. B = raw base, V = constant, S = sorted, J = join.
# Tags on joins act on children. A sorted leaf's gate already includes all
# of its own clamps. Flags never change the multiset.
@cell
class Rope:
    kind: str
    h: Gate
    height: int = 1
    left: Rope | None = None
    right: Rope | None = None
    base: Index | None = None
    start: int = 0
    flip: bool = False
    tag: tuple | None = None

def raw(base, i, j):
    p, q = base.at(j), base.at(i)
    return Rope('B', Gate('base', j-i, mass(p)-mass(q), data=(p,q,base.bits)),
                base=base, start=i)

def constant(x, n):
    return Rope('V', Gate('const', n, n*x, data=x))

def compose(old, new):
    if not old or not new:
        return old or new
    return sat(old[0], *new), sat(old[1], *new)

def act(t, rev=False, tag=None):
    if not t or not (rev or tag):
        return t
    if tag and tag[0] == tag[1]:
        return constant(tag[0], t.h.n)
    if t.kind == 'V':
        return constant(sat(t.h.data, *tag), t.h.n) if tag else t
    h = capped(t.h, *tag) if tag else t.h
    return replace(t, h=h, flip=t.flip ^ rev,
                   tag=None if t.kind == 'S' else compose(t.tag, tag))

def kids(t):
    assert t.kind == 'J'
    a, b = (t.right, t.left) if t.flip else (t.left, t.right)
    return act(a, t.flip, t.tag), act(b, t.flip, t.tag)

def node(a, b):
    h = Gate('plus', a.h.n+b.h.n, a.h.s+b.h.s, a.h, b.h)
    return Rope('J', h, max(a.height,b.height)+1, a,b)

def balance(a,b):
    if a.height > b.height+1:
        l, r = kids(a)
        if l.height >= r.height:
            return node(l,node(r,b))
        x, y = kids(r)
        return node(node(l,x), node(y,b))
    if b.height > a.height+1:
        l, r = kids(b)
        if r.height >= l.height:
            return node(node(a,l),r)
        x, y = kids(l)
        return node(node(a,x), node(y,r))
    return node(a,b)

def join(a,b):
    if not a or not b:
        return a or b
    if a.height > b.height+1:
        l, r = kids(a)
        return balance(l, join(r,b))
    if b.height > a.height+1:
        l, r = kids(b)
        return balance(join(a,l), r)
    return node(a,b)

def split(t, i, w):
    if i == 0:
        return None, t
    n = t.h.n
    if i == n:
        return t, None
    assert 0 < i < n
    if t.kind == 'J':
        l, r = kids(t)
        if i <= l.h.n:
            a, b = split(l, i, w)
            return a, join(b,r)
        a, b = split(r, i-l.h.n, w)
        return join(l,a), b
    if t.kind == 'V':
        return constant(t.h.data,i), constant(t.h.data,n-i)
    k = n-i if t.flip else i
    if t.kind == 'B':
        j = t.start
        a, b = raw(t.base,j,j+k), raw(t.base,j+k,j+n)
    else:
        u, v = cut(t.h,w,k)
        a, b = Rope('S',u), Rope('S',v)
    if t.flip:
        a, b = b, a
    return act(a,t.flip,t.tag), act(b,t.flip,t.tag)

def isolate(t,i,j,w):
    a, rest = split(t,i,w)
    b, c = split(rest,j-i,w)
    return a,b,c

def apply(t, op, w):
    kind, i, j, *args = op
    if i == j:
        return t
    a,b,c = isolate(t,i,j,w)
    if kind == 'sort':
        b = Rope('S',b.h,flip=args[0])
    elif kind == 'rev':
        b = act(b,True)
    elif kind == 'clip':
        b = act(b,False,tuple(args))
    elif kind == 'copy':
        p = args[0]
        b = isolate(t,p,p+j-i,w)[1]  # original source, including overlap
    elif kind == 'move':
        a,c = split(join(a,c),args[0],w)
    else:
        raise ValueError(kind)
    return join(join(a,b),c)

def point(t, i, w, ready=None):
    """Descend without pushing, including on a frozen snapshot."""
    tag = None
    while True:
        if t.flip:
            i = t.h.n-1-i
        tag = compose(t.tag, tag)
        if t.kind == 'J':
            if i < t.left.h.n:
                t = t.left
            else:
                i -= t.left.h.n
                t = t.right
        else:
            break
    if t.kind == 'S':
        x = select(t.h,w,i)[0] if ready is None else kth(ready[t.h],None,w,i)
    elif t.kind == 'B':
        x = t.base.value(t.start+i)
    else:
        x = t.h.data
    return sat(x, *tag) if tag else x

# Incremental conversion of a frozen rope to a new prefix index.
# A band contains no cut pivot and no clip endpoint, or is a singleton.
# Partial trees of histograms and array prefixes are path-copied.
def plan(t, w):
    seen, roots, stack = set(), {}, [t]
    while stack:
        r = stack.pop()
        if r in seen:
            continue
        seen.add(r)
        if r.kind == 'J':
            stack.extend([r.left,r.right])
        elif r.kind == 'S':
            roots[r.h] = None
    roots = tuple(roots)
    nodes = tuple(order(roots))
    cuts = {0, 1 << w}
    for h in nodes:
        if h.op in ('low','high'):
            cuts.update((h.data,h.data+1))
        if h.op == 'clip':
            a, b, _ = h.data
            cuts.update((a,a+1,b,b+1))
    edges = sorted(cuts)
    return roots, nodes, tuple(zip(edges, edges[1:])) if roots else ()

@cell
class Stream:
    n: int
    left: Stream | None = None
    right: Stream | None = None
    src: Gate | None = None
    start: int = 0

def stream_table(nodes, a, b):
    """A shared expression of nonempty streams with unary paths removed."""
    d = {}
    for h in nodes:
        t = h.op
        v = None
        if t == 'base':
            l = below(*h.data, a)[0]
            r = below(*h.data, b)[0]
            if l < r:
                v = Stream(r-l,src=h,start=l)
        elif t == 'const':
            if a <= h.data < b:
                v = Stream(h.n,src=h)
        elif t == 'plus':
            p, q = d[h.x], d[h.y]
            v = Stream(p.n+q.n,p,q) if p and q else p or q
        elif t in ('low','high'):
            assert b <= h.data or a > h.data
            if (t == 'low') == (b <= h.data):
                v = d[h.x]
        else:
            lo, hi, _ = h.data
            if lo < a and b <= hi:
                v = d[h.x]
        d[h] = v
    return d

def emit(v, i, j):
    """Unfold only the requested interval of a nonempty binary stream."""
    stack = [(v,i,j)]
    while stack:
        s,l,r = stack.pop()
        if s.src:
            g = s.src
            for k in range(l,r):
                yield g.data if g.op == 'const' else kth(*g.data,s.start+k)
        else:
            m = s.left.n
            if r > m:
                stack.append((s.right,max(l-m,0),r-m))
            if l < m:
                stack.append((s.left,l,min(r,m)))

@cell
class Freeze:
    source: Rope
    roots: tuple
    nodes: tuple
    bands: tuple
    hist: tuple
    index: Index
    block: int
    budget: int
    band: int = 0
    skip: int = 0

    @staticmethod
    def start(t,w,k):
        roots,nodes,bands = plan(t,w)
        n = t.h.n
        block = (n+k-1)//k
        # Each nonlast visit emits block entries. There are <= n entries
        # across the distinct output roots. The final pass also takes <= k units.
        budget = (len(bands)+2*k+k-1)//k
        return Freeze(t,roots,nodes,bands,(None,)*len(roots),
                      Index(w,n.bit_length()),block,budget)

    def unit(self):
        w, n = self.index.bits, self.source.h.n
        if self.band == len(self.bands):
            ready = dict(zip(self.roots,self.hist))
            idx = self.index
            for i in range(idx.size,min(n,idx.size+self.block)):
                idx = idx.append(point(self.source,i,w,ready))
            return replace(self,index=idx)
        out = list(self.hist)
        a,b = self.bands[self.band]
        if b-a == 1:
            before, after = eval_all(self.nodes,a), eval_all(self.nodes,b)
            for j,h in enumerate(self.roots):
                cnt = after[h][0] - before[h][0]
                if cnt:
                    out[j] = inc(out[j],w,a,cnt)
        else:
            tab = stream_table(self.nodes,a,b)
            start, end = self.skip, self.skip+self.block
            pos = 0
            for j,h in enumerate(self.roots):
                v = tab[h]
                if v:
                    l,r = max(0,start-pos), min(v.n,end-pos)
                    if l < r:
                        for x in emit(v,l,r):
                            out[j] = inc(out[j],w,x)
                    pos += v.n
            if pos > end:
                return replace(self,hist=tuple(out),skip=end)
        return replace(self,hist=tuple(out),band=self.band+1,skip=0)

    def tick(self):
        f = self
        for _ in range(self.budget):
            if f.index.size == f.source.h.n:
                break
            f = f.unit()
        return f

@cell
class Version:
    """Public handle. All updates return a child, even for empty ranges."""
    root: Rope
    bits: int
    epoch: int
    phase: str = 'warm'
    age: int = 0
    job: Freeze | None = None
    replay: Rope | None = None
    todo: tuple = ()

    @staticmethod
    def build(values, bits=32, epoch=None):
        n = len(values)
        k = isqrt(n-1)+1 if n else 0
        if epoch is not None:
            k = epoch
        if not n or not 1 <= k <= n or not 1 <= bits <= 256:
            raise ValueError('need n > 0, 1 <= epoch <= n and 1 <= bits <= 256')
        base = Index(bits, n.bit_length())
        for x in values:
            if not isinstance(x,int) or not 0 <= x < 1 << bits:
                raise ValueError(x)
            base = base.append(x)
        return Version(raw(base,0,n),bits,k)

    def __len__(self):
        return self.root.h.n

    def _check(self,i,j):
        if not 0 <= i <= j <= len(self):
            raise IndexError((i,j))

    def _edit(self,op):
        self._check(op[1],op[2])
        t, w, k, i = self.root,self.bits,self.epoch,self.age+1
        new = apply(t,op,w)
        if self.phase == 'warm':
            return Version(new,w,k,'build') if i==k else Version(new,w,k,'warm',i)
        q = self.todo + (op,)
        if self.phase == 'build':
            job = (self.job or Freeze.start(t,w,k)).tick()
            if i == k:
                assert job.index.size == len(self)
                return Version(new,w,k,'catch',replay=raw(job.index,0,len(self)),todo=q)
            return Version(new,w,k,'build',i,job=job,todo=q)
        shadow = apply(apply(self.replay,q[0],w),q[1],w)
        if i == k:
            assert len(q)==2
            return Version(shadow,w,k,'build')
        return Version(new,w,k,'catch',i,replay=shadow,todo=q[2:])

    def sort(self,i,j,descending=False):
        return self._edit(('sort',i,j,bool(descending)))

    def reverse(self,i,j):
        return self._edit(('rev',i,j))

    def clip(self,i,j,lo,hi):
        if not 0 <= lo <= hi < 1 << self.bits:
            raise ValueError((lo,hi))
        return self._edit(('clip',i,j,lo,hi))

    def fill(self,i,j,x):
        return self.clip(i,j,x,x)

    def set(self,i,x):
        return self.fill(i,i+1,x)

    def copy(self,src,dst,length):
        self._check(src,src+length)
        return self._edit(('copy',dst,dst+length,src))

    def move(self,i,j,p):
        """Cut [i,j) and insert at gap p of the shortened array."""
        if not 0 <= p <= len(self)-(j-i):
            raise IndexError(p)
        return self._edit(('move',i,j,p))

    def get(self,i):
        self._check(i,i+1)
        return point(self.root,i,self.bits)

    def stats(self,i,j,lo=0,hi=None):
        """Count and sum in positions [i,j) with values in [lo,hi)."""
        self._check(i,j)
        if hi is None:
            hi = 1 << self.bits
        if not 0 <= lo <= hi <= 1 << self.bits:
            raise ValueError((lo,hi))
        if i == j:
            return 0,0
        h = isolate(self.root,i,j,self.bits)[1].h
        if lo==0 and hi == 1 << self.bits:
            return h.n,h.s
        nodes = order([h])
        a,b = eval_all(nodes,lo)[h]
        c,d = eval_all(nodes,hi)[h]
        return c-a,d-b

    def quantile(self,i,j,k):
        self._check(i,j)
        if not 0 <= k < j-i:
            raise IndexError(k)
        return select(isolate(self.root,i,j,self.bits)[1].h,self.bits,k)[0]

    def smallest_sum(self,i,j,k):
        self._check(i,j)
        if not 0 <= k <= j-i:
            raise IndexError(k)
        if k==j-i:
            return self.stats(i,j)[1]
        return select(isolate(self.root,i,j,self.bits)[1].h,self.bits,k)[1]

    def materialize(self):
        """Independent blocking run of the same bounded-work freezer."""
        f = Freeze.start(self.root,self.bits,self.epoch)
        while f.index.size != len(self):
            f = f.tick()
        return [f.index.value(i) for i in range(len(self))]
