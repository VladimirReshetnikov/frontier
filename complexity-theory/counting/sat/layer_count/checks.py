"""Independent finite checks of arithmetic, signed links and applications."""
import random
from collections import Counter
from math import comb,prod
from itertools import product,combinations
from circuit import diff,words,lit


def periodic():
    tests=0
    trunc=0
    for p,q in [(2,2),(2,4),(2,8),(3,3),(3,9),(5,5)]:
        for r in range(q):
            f=lambda j:int(j%q==r)
            c=[diff(f,j) for j in range(3*q+4)]
            assert all(v%p**(k//q)==0 for k,v in enumerate(c))
            for j in range(len(c)):
                assert sum(comb(j,a)*c[a] for a in range(j+1))==f(j)
                tests+=1
        # Independent selection counts for three weight tests.
        for P in range(1,5):
            powers=(3*q+2,3*q+1,3*q)
            rng=random.Random(q*100+P)
            allowed=[{x for x in range(q) if rng.randrange(2)} for _ in powers]
            total=0
            expected=prod(int(n%q in S) for n,S in zip(powers,allowed))
            grid=[[comb(n,j)*diff(lambda a:int(a%q in S),j)
                    for j in range(n+1)] for n,S in zip(powers,allowed)]
            for idx in product(*(range(n+1) for n in powers)):
                v=prod(row[j] for row,j in zip(grid,idx))
                if sum(idx)>q*(P+3):
                    assert v%(p**P)==0
                    trunc+=bool(v)
                else:
                    total+=v
            assert (total-expected)%p**P==0
    print('Difference and divisibility checks:',tests)
    print('Nonzero integer products omitted safely:',trunc)


def linked():
    # Rows depend on conjunctions of signed switches and lower signals.
    # Variables 1,2 are switches, variables 3,4,5 are child signals.
    rows=[[(1,3),(-1,-4),(2,5)],[(1,-3),(2,4),(-2,-5)]]
    # Group by row and by destination. A rank encodes links, not terms.
    cells={}
    for i,row in enumerate(rows):
        for j,t in enumerate(row):
            for a in t:
                group=int(abs(a)>2)
                cells.setdefault((i,group),[]).append((i,j,a))
    cells=list(cells.values())
    profiles=codes=valid=0
    for p,q,P in [(2,2,4),(3,3,4)]:
        for parity in [(0,0),(0,1),(1,1)]:
            coef=Counter()
            for nums in product(*(range(len(c)+1) for c in cells)):
                profiles+=1
                subsets_by_cell=[list(combinations(c,e)) for c,e in zip(cells,nums)]
                for ranks in product(*(range(1<<(len(a)-1).bit_length()) for a in subsets_by_cell)):
                    codes+=1
                    if any(i>=len(a) for i,a in zip(ranks,subsets_by_cell)):
                        continue
                    links=set(l for i,a in zip(ranks,subsets_by_cell) for l in a[i])
                    if any(len({(i,j,a) in links for a in t})>1
                           for i,row in enumerate(rows) for j,t in enumerate(row)):
                        continue
                    valid+=1
                    w=prod(diff(lambda k:int(k%q==parity[i]),
                                sum((i,j,t[0]) in links for j,t in enumerate(row)))
                           for i,row in enumerate(rows))
                    signs={a for _,_,a in links}
                    for y in words(2):
                        if sum(y)>1 or any(not lit(a,y) for a in signs if abs(a)<=2):
                            continue
                        for y2 in words(3):
                            v=w
                            for j,t in enumerate(y2,3):
                                pair=(j in signs,-j in signs)
                                v*={(False,False):(1,0),(True,False):(0,1),
                                    (False,True):(1,-1),(True,True):(0,0)}[pair][t]
                            coef[y,y2]+=v
            for y,z in product(words(2),words(3)):
                if sum(y)>1: continue
                got=sum(coef[y,y2]*prod(b for a,b in zip(y2,z) if a) for y2 in words(3))
                expected=prod(int(sum(prod(lit(a,y+z) for a in t) for t in row)%q==parity[i])
                              for i,row in enumerate(rows))
                assert (got-expected)%(p**P)==0
    print('Link profiles, rank strings, copy-consistent choices:',profiles,codes,valid)


def digits():
    count=0
    rng=random.Random(94)
    for M in (7**12,3**15,5**17,6**8):
        for _ in range(20):
            rows=[[rng.randrange(-2*M,2*M) for _ in range(8)] for _ in range(3)]
            direct=sum(prod(t) for t in zip(*rows))
            bits=8
            R=range((M.bit_length()+bits-1)//bits)
            result=0
            for idx in product(R,repeat=3):
                z=sum(prod(((x%M)>>(b*bits))%256 for x,b in zip(t,idx)) for t in zip(*rows))
                assert z<1<<(3+3*bits+1)
                result+=z<<(sum(idx)*bits)
            assert result%M==direct%M
            count+=1
    print('Signed digit contractions:',count)


def sparse_sets():
    # Count independent k-subsets in the complement via direct pair tests
    # and compare with ordered assignments to k clique positions.
    rng=random.Random(631)
    tests=0
    for n in range(3,9):
        edges=set(t for t in combinations(range(n),2) if rng.randrange(2))
        for k in range(1,5):
            if k>n: continue
            cnt=sum(all(t in edges for t in combinations(s,2)) for s in combinations(range(n),k))
            by_tuples=sum(all(tuple(sorted(t)) in edges for t in combinations(s,2))
                          for s in product(range(n),repeat=k))
            assert by_tuples==cnt*prod(range(1,k+1))
            tests+=1
    print('Clique counts vs ordered tuples:',tests)


def pivot():
    tests=0
    for m in range(1,11):
        for K in range(1,5):
            for w in words(m):
                z=sum(w)
                # Check every pivot and suffix count against direct weight.
                for j in range(1,K+1):
                    ways=sum(w[t] and sum(w[:t])==K-1 and sum(w[t+1:])==j for t in range(m))
                    assert ways==int(z==K+j)
                    tests+=1
                if z<=2*K:
                    for r in range(K+1):
                        assert sum((-1)**(j-r)*comb(j,r)*comb(z,j)
                                   for j in range(r,2*K+1))==int(z==r)
    print('Unique-pivot tests:',tests)


if __name__=='__main__':
    if not __debug__: raise SystemExit('Assertions must be enabled')
    periodic()
    linked()
    digits()
    sparse_sets()
    pivot()

