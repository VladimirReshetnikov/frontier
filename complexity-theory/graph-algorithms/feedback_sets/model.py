"""Executable model of weighted compression, with exact truncated arithmetic.
States are 0 (delete) and 1 (keep). The small-instance solver takes a feedback
set X. It uses tree messages for the local tables and an exhaustive final forest test.
"""
from itertools import product
from collections import Counter, defaultdict
from branches import branches


class Poly:
    """Z[z,t]/(z^(k+1), t^(m+1)). Each run sets the two class bounds."""
    k = m = 0

    def __init__(self, data):
        if isinstance(data, int):
            data = {(0,0): data}
        self.a = {ij:v for ij,v in data.items()
                  if v and ij[0] <= self.k and ij[1] <= self.m}

    def __bool__(self):
        return bool(self.a)

    def __add__(self, other):
        if isinstance(other, int):
            other = Poly(other)
        a = self.a.copy()
        for ij,v in other.a.items():
            a[ij] = a.get(ij,0)+v
        return Poly(a)

    __radd__ = __add__

    def __mul__(self, other):
        if isinstance(other, int):
            return Poly({ij:v*other for ij,v in self.a.items()})
        a = defaultdict(int)
        for (i,j),v in self.a.items():
            for (u,w),b in other.a.items():
                if i+u <= self.k and j+w <= self.m:
                    a[i+u,j+w] += v*b
        return Poly(a)

    __rmul__ = __mul__

    def inverse(self):
        assert self.a.get((0,0)) == 1
        delta = 1 + (-1)*self
        p = s = Poly(1)
        for _ in range(self.k+self.m):
            p = p*delta
            if not p:
                break
            s = s+p
        return s

    def specialize(self):
        return [sum(v for (i,j),v in self.a.items() if i==u)
                for u in range(self.k+1)]


def mul(factors):
    ans = Poly(1)
    for a in factors:
        ans = ans*a
    return ans


def assignments(vertices):
    vs = sorted(vertices)
    for a in product(range(2),repeat=len(vs)):
        yield dict(zip(vs,a))


def forest(vs, es):
    par = {u:u for u in vs}
    def rep(x):
        while par[x] != x:
            x = par[x]
        return x
    for u,v in es:
        a,b = rep(u),rep(v)
        if a==b:
            return False
        par[a] = b
    return True


def brute(n, edges, k, weights, tables):
    ans = [0]*(k+1)
    for s in assignments(range(n)):
        d = n-sum(s.values())
        if d > k or not forest(s,[(a,b) for a,b in edges if s[a] and s[b]]):
            continue
        v = 1
        for a in s:
            if isinstance(weights[a],(list,tuple)):
                v *= weights[a][s[a]]
            elif not s[a]:
                v *= weights[a]
        for a,b in edges:
            v *= tables[a,b][s[a]][s[b]]
        ans[d] += v
    return ans


def deformed(edges, tables):
    W = {}
    for a,b in edges:
        for i,j in product(range(2),repeat=2):
            v = Poly({(0,0):1,(0,1):tables[a,b][i][j]-1})
            W[a,b,i,j] = W[b,a,j,i] = v
    return W


def joint(f00, f01, f10, off, on, u, v, live, unary, net):
    """Separate two unary factors and a link, possibly one of many in parallel."""
    inv = f00.inverse()
    unary[u][1] = unary[u][1]*f10*inv
    unary[v][1] = unary[v][1]*f01*inv
    if live:
        ratio = f00*f10.inverse()*f01.inverse()
        a,b = tuple(sorted((u,v)))
        oldoff, oldon = net[a,b]
        net[a,b] = (oldoff*off*ratio, (oldoff*on+oldon*off)*ratio)
    return f00


def small_piece(C, bs, att, edges, W, z, unary, net, live):
    """Sum the interior by tree messages and isolate a path by pinning."""
    adj = {u:[] for u in C}
    for u,v in edges:
        if u in C and v in C:
            adj[u].append(v)
            adj[v].append(u)
    root = bs[0][1] if bs else min(C)
    parent = {root:None}
    preorder = [root]
    for u in preorder:
        for v in adj[u]:
            if v not in parent:
                parent[v] = u
                preorder.append(v)
    assert len(parent)==len(C)

    def at(bstate, active):
        ext = defaultdict(list)
        for b,u in bs:
            ext[u].append((b,bstate))
        for i,(x,u) in enumerate(att):
            ext[u].append((x,int(i==active)))
        def total(forced):
            msg = {}
            for u in reversed(preorder):
                a = [z[u][j]*mul(W[x,u,i,j] for x,i in ext[u]) *
                     mul(msg[v][j] for v in adj[u] if parent[v]==u)
                     for j in (0,1)]
                if u in forced:
                    a[0] = Poly(0)
                p = parent[u]
                if p is None:
                    return a[0]+a[1]
                msg[u] = [a[0]*W[u,p,0,j] + a[1]*W[u,p,1,j] for j in (0,1)]
        all_states = total(set())
        connected = Poly(0)
        if bs and bstate and active is not None:
            path = set()
            u = att[active][1]
            while u is not None:
                path.add(u)
                u = parent[u]
            connected = total(path)
        return all_states+(-1)*connected,connected
    f00 = at(0,None)[0]
    if bs:
        b = bs[0][0]
        f10 = at(1,None)[0]
        unary[b][1] = unary[b][1]*f10*f00.inverse()
    for i,(x,_) in enumerate(att):
        f01 = at(0,i)[0]
        unary[x][1] = unary[x][1]*f01*f00.inverse()
        if bs and (x,('v',b)) in live:
            off,on = at(1,i)
            ratio = f00*f01.inverse()*f10.inverse()
            a,c = sorted((x,b))
            p,q = net[a,c]
            net[a,c] = p*off*ratio, (p*on+q*off)*ratio
    return f00


def compress(n, edges, X, z, W, branch):
    pin,forbid,H,parts,live = branch
    pin = dict(pin)
    # A repeated label in a component cannot be kept in this branch.
    for C,bs,att in parts:
        if len(bs)>=2:
            for x,count in Counter(x for x,u in att).items():
                if count>1:
                    if pin.get(x,False):
                        return Poly(0),{},[],{},[]
                    pin[x]=False
    base = set(X)|H
    U = {v:z[v][:] for v in base}
    net = defaultdict(lambda: (Poly(1),Poly(0)))
    const = Poly(1)
    # Edge tables have keys (state at first end, state at second end, link bit).
    E = []
    def add(u,v):
        E.append((u,v,{(i,j,i*j):W[u,v,i,j] for i,j in product(range(2),repeat=2)}))
    for a,b in edges:
        if a not in base or b not in base:
            continue
        if a in H and b in H:
            add(a,b)
        else:
            if b in X and a in H:
                a,b = b,a
            const *= joint(W[a,b,0,0],W[a,b,0,1],W[a,b,1,0],
                           Poly(0),W[a,b,1,1],a,b,(a,('v',b)) in live,U,net)
    for idx,(C,bs,att) in enumerate(parts):
        if len(bs) <= 1:
            const *= small_piece(C,bs,att,edges,W,z,U,net,live)
            continue
        for u in C:
            U[u] = z[u][:]
        for a,b in edges:
            if a in C and b in C:
                add(a,b)
        for b,u in bs:
            add(b,u)
        for x,u in att:
            if (x,('c',idx)) in live and pin.get(x,True):
                add(x,u)
            else:
                assert pin[x] == 0
                U[u] = [U[u][i]*W[x,u,0,i] for i in range(2)]
    for (a,b),(off,on) in net.items():
        E.append((a,b,{(0,0,0):Poly(1),(0,1,0):Poly(1),(1,0,0):Poly(1),
                       (1,1,0):off,(1,1,1):on}))
    # Eliminate degree-one or degree-two interiors of many-port components.
    # A loop made by suppressing degree two is rejected when both links are on.
    while True:
        deg = Counter(a for a,b,t in E)+Counter(b for a,b,t in E)
        u = next((v for v in sorted(set(U)-base) if deg[v] <= 2),None)
        if u is None:
            break
        ports = []
        keep = []
        for a,b,t in E:
            if a == u:
                ports.append((b,t))
            elif b == u:
                ports.append((a,{(j,i,h):v for (i,j,h),v in t.items()}))
            else:
                keep.append((a,b,t))
        E = keep
        w = U.pop(u)
        if not ports:
            const *= sum(w)
            continue
        v,A = ports[0]
        if len(ports)==1:
            U[v] = [U[v][j]*sum(a*w[i] for (i,y,h),a in A.items() if j==y)
                    for j in range(2)]
            continue
        r,B = ports[1]
        T = defaultdict(lambda:Poly(0))
        for (i,j,h),a in A.items():
            for (ii,l,g),b in B.items():
                if i==ii:
                    T[j,l,h*g] += a*b*w[i]
        if r==v:
            U[v] = [U[v][j]*T[j,j,0] for j in range(2)]
        else:
            E.append((v,r,T))
    return const,U,E,pin,forbid


def evaluate(compiled):
    const,U,E,pin,forbid = compiled
    ans = Poly(0)
    for s in assignments(U):
        if any(s[x]!=v for x,v in pin.items()) or any(s[x]*s[y] for x,y in forbid):
            continue
        w = const * mul(U[u][i] for u,i in s.items())
        if not w:
            continue
        opts = [[(a,b,h,v) for (i,j,h),v in T.items() if s[a]==i and s[b]==j and v]
                for a,b,T in E]
        for cfg in product(*opts):
            if forest(U,[(a,b) for a,b,h,v in cfg if h]):
                ans += w*mul(v for a,b,h,v in cfg)
    return ans


def solve(n, edges, X, k, weights=None, tables=None, d=2, stats=None):
    edges = sorted(tuple(sorted(e)) for e in edges)
    assert len(set(edges))==len(edges) and all(0<=a<b<n for a,b in edges)
    weights = [1]*n if weights is None else weights
    tables = {e:[[1,1],[1,1]] for e in edges} if tables is None else tables
    Poly.k,Poly.m = k,len(edges)+n
    W = deformed(edges,tables)
    z = []
    for w in weights:
        if isinstance(w,(list,tuple)):
            z.append([Poly({(1,0):1,(1,1):w[0]-1}),Poly({(0,0):1,(0,1):w[1]-1})])
        else:
            # A deletion-only factor needs no deformation, since z=0
            # already suppresses the deleted state in every baseline.
            z.append([Poly({(1,0):w}),Poly(1)])
    value = Poly(0)
    for b in branches(n,edges,X,k,d,stats):
        if stats is not None:
            stats['leaves'] += 1
            stats['multi'] += sum(len(bs)>=2 for _,bs,_ in b[3])
        value += evaluate(compress(n,edges,X,z,W,b))
    return value.specialize()

