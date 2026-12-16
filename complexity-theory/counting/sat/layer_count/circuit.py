"""An executable small-instance model of the request identities.

Signals are numbered from 1. Negative indices denote complements.
('c', clauses) is a CNF. ('m', allowed, summands) tests a sum of
products modulo q. All gates in a layer read only the level below.
The model lists masks and monomials explicitly, so it is exponential.
"""
from collections import Counter
from itertools import combinations, product
from math import comb, prod


def words(n):
    return list(product((0, 1),repeat=n))


def lit(i, z):
    return z[i-1] if i>0 else 1-z[-i-1]


def gate(G,z,q):
    if G[0]=='c':
        return int(all(any(lit(i,z) for i in c) for c in G[1]))
    t=sum(prod(lit(i,z) for i in M) for M in G[2])
    return int(t%q in G[1])


def value(layer,z,q):
    return tuple(gate(g,z,q) for g in layer)


def diff(f,k):
    return sum((-1)**(k-j)*comb(k,j)*f(j) for j in range(k+1))


def subsets(s):
    for j in range(len(s)+1):
        yield from combinations(s,j)


def weight(bits):
    return sum(bits)


def bad_words(layer,y,z):
    return tuple(bit*int(not any(lit(i,z) for i in c))
                 for g,bit in zip(layer,y) if g[0]=='c' for c in g[1])


def pass_rows(rows,w,p):
    return all(sum(a*v for a,v in zip(row,w))%p==0 for row in rows)


def add_term(ans,c,positions,n):
    """One local signed expansion. Duplicate uses of a signal merge."""
    used=set(positions)
    positive={j for j in used if j>0}
    negative={-j for j in used if j<0}
    if positive & negative:
        return
    for T in subsets(sorted(negative)):
        required=positive.union(T)
        ans[tuple(int(i in required) for i in range(1,n+1))]+=c*(-1)**len(T)


def expand(layer,y,rows,n,p,q,precision,design=False):
    """Return the signed coefficients of all next requests modulo p^P."""
    # Each position is None if one of its current mask literals is false.
    words_of_failure=[tuple(-j for j in c) if bit else None
                      for G,bit in zip(layer,y) if G[0]=='c' for c in G[1]]
    tests=[]
    for row in rows:
        seq=[term for a,term in zip(row,words_of_failure)
             for _ in range(a) if term is not None]
        tests.append((seq,lambda j:int(j%p==0)))
    if not design:
        for bit,G in zip(y,layer):
            if bit and G[0]=='m':
                tests.append((G[2],lambda j,S=G[1]:int(j%q in S)))
    bound=q*(precision+len(tests))
    mod=p**precision
    parts=[]
    for terms,f in tests:
        cs=[diff(f,j) for j in range(len(terms)+1)]
        opts=[]
        for marks in subsets(list(range(len(terms)))):
            c=cs[len(marks)]%mod
            if c:
                opts.append((c,len(marks),tuple(i for j in marks for i in terms[j])))
        parts.append(opts)
    ans=Counter()
    for choice in product(*parts):
        c=prod(t[0] for t in choice)
        if sum(t[1] for t in choice)>bound:
            assert c%mod==0
            continue
        add_term(ans,c,[i for t in choice for i in t[2]],n)
    return {k:v%mod for k,v in ans.items() if v%mod}


def request(y,z):
    return int(all(not a or b for a,b in zip(y,z)))


def candidate_rows(m,p):
    # Finite test family. Pair rows are tried before singletons. The
    # singletons guarantee progress on these tiny unshortened words.
    for i,j in combinations(range(m),2):
        for x in range(1,p):
            yield tuple(1 if k==i else x if k==j else 0 for k in range(m))
    for i in range(m):
        yield tuple(int(k==i) for k in range(m))


def simulate(layers,n,p,q):
    """Build matrices for all masks, using lower transfers to score each row.

    The tiny model caches complete lower tables. The paper instead uses a
    depth-first computation, sparse codes, and network contraction.
    """
    X=words(n)
    stats=Counter()
    lower={y:tuple(request(y,x) for x in X) for y in words(n)}
    true=X
    width=n
    for layer in reversed(layers):
        m=sum(len(G[1]) for G in layer if G[0]=='c')
        Y=words(len(layer))
        precision=n+len(layer)+1
        mod=p**precision
        def evaluate(y,rows,design):
            d=expand(layer,y,rows,width,p,q,precision,design)
            stats['transfers']+=1
            stats['terms']+=len(d)
            return tuple(sum(v*lower[k][u] for k,v in d.items())%mod
                         for u in range(len(X)))

        rows=[]
        # The true count here is used only for auditing the greedy algorithm.
        def oracle(rows):
            vals={y:evaluate(y,rows,True) for y in Y}
            trial=sum(sum(v) for v in vals.values())%mod
            direct=sum(pass_rows(rows,bad_words(layer,y,z),p)
                       for y in Y for z in true)
            assert trial==direct
            stats['candidate counts']+=1
            return trial
        current=oracle([])
        for _ in range(m):
            proposals=[(oracle(rows+[row]),j,row)
                       for j,row in enumerate(candidate_rows(m,p))]
            best,_,row=min(proposals)
            if best==current:
                break
            current=best
            rows.append(row)
        assert all(pass_rows(rows,bad_words(layer,y,z),p)==
                   (not any(bad_words(layer,y,z))) for y in Y for z in true)
        stats['rows chosen']+=len(rows)
        stats['raw tests']+=m
        new={y:evaluate(y,rows,False) for y in Y}
        true=[value(layer,z,q) for z in true]
        assert all(new[y]==tuple(request(y,z) for z in true) for y in Y)
        stats['pointwise final checks']+=len(Y)*len(X)
        lower=new
        width=len(layer)
    assert width==1
    return [sum(v for x,v in zip(X,lower[(1,)]) if weight(x)==i) for i in range(n+1)],stats


def examples():
    # Shared subexpressions and several signs on the same child.
    # AND(x1 OR x2 OR NOT x3, NOT x1 OR x3, x2 OR x3)
    cnf=[[('c',[(-1,),(-2,),(-3,)])],
         [('c',[(-1,),(-2,),(3,)]),('c',[(1,),(-3,)]),('c',[(-2,),(-3,)])]]
    layered=[[('c',[(1,2),(-1,3)])],
             [('m',{0,1},[(1,),(-2,),(1,3),(-3,),(-1,2)]),
              ('c',[(1,-2),(3,)]),('c',[(-1,-2)])],
             [('c',[(1,2),(-3,)]),('m',{1},[(1,),(2,),(-3,)]),
              ('c',[(-1,2),(1,3)])]]
    return [(cnf,3,2,2)]+[(layered,3,p,q) for p,q in [(2,2),(2,4),(3,3)]]


if __name__=='__main__':
    if not __debug__: raise SystemExit('Assertions must be enabled')
    for args in examples():
        hist,s=simulate(*args)
        print('Depth, p, q:',len(args[0]),*args[2:],'Hamming histogram:',hist,dict(s))

