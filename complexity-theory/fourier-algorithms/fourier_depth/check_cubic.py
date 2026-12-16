"""Exact tests of the cell construction. No external packages needed."""
from itertools import product, combinations
from random import Random

def run(b):
    rand=Random(3400+b)
    n=9*b
    directions=[(1,0),(0,1),(1,1),(1,2)]
    shifts=[[9*i+3*((u-x)%3)+(v-y)%3
             for i in range(b) for u,v in product(range(3),repeat=2)]
            for x,y in directions]
    def diff(j,v):
        return [x-v[t] for x,t in zip(v,shifts[j])]
    def sub(x,y):
        return [a-b for a,b in zip(x,y)]
    def plus(x,y):
        return [a+b for a,b in zip(x,y)]
    # Choose nine permutations with expansion on complete cells.
    trials=0
    while True:
        trials+=1
        perm=[rand.sample(range(b),b) for _ in range(9)]
        if all(sum(h[i] not in S for h in perm for i in S)>=len(S)
               for a in range(1,b//2+1)
               for S in map(set,combinations(range(b),a))): break
        assert trials<100
    P=[9*perm[v][i]+v for i in range(b) for v in range(9)]
    assert sorted(P)==list(range(n))
    Pinv=[P.index(i) for i in range(n)]
    def forward(x):
        out=[plus(diff(j,x[j]),x[j+1]) for j in range(3)]
        out.append(plus(diff(3,x[3]),[x[0][t] for t in P]))
        return out
    def inverse(y):
        z=y.copy()
        for j in range(1,4): z[j]=sub(z[j],diff(j,z[j-1]))
        for j in (2,1): z[j]=plus(z[j],diff(j,z[j-1]))
        x=[[z[3][t] for t in Pinv]]
        for j in range(3): x.append(sub(z[j],diff(j,x[j])))
        return x
    # Integer inverse, degrees and absence of four-cycles.
    rows=[set() for _ in range(4*n)]
    for col in range(4*n):
        x=[[0]*n for _ in range(4)]
        x[col//n][col%n]=1
        y=forward(x)
        assert inverse(y)==x and forward(inverse(x))==x
        coeff=sum(y,[])
        assert sum(map(abs,coeff))==3
        for row,t in enumerate(coeff):
            assert t in (0,1,-1)
            if t: rows[row].add(col)
    assert all(len(row)==3 for row in rows)
    assert all(len(s&t)<=1 for s,t in combinations(rows,2))
    # Verify connectivity of each individual 72-vertex cell after
    # deleting the links from fourth-layer rows to first-layer columns.
    for i in range(b):
        adj={}
        for j in range(4):
            for c in range(9):
                row=j*n+9*i+c
                for col in rows[row]:
                    if j==3 and col<n: continue
                    assert (col%n)//9==i
                    adj.setdefault(row,set()).add(col+4*n)
                    adj.setdefault(col+4*n,set()).add(row)
        seen=set()
        stack=[9*i]
        while stack:
            v=stack.pop()
            if v not in seen:
                seen.add(v)
                stack.extend(adj[v]-seen)
        assert len(seen)==72
    print(f'{b} cells, side {4*n}: integer two-sided inverse, cubic support, '
          'no squares, connectivity and coarse cuts passed')

if __name__=='__main__':
    if not __debug__: raise SystemExit('Assertions must be enabled')
    for b in [1,2,5,8,12]: run(b)
