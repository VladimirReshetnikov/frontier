"""Structural counters. These are not machine instructions or timing data."""
import csv, sys, random, math
import ranksort as rs

# Count each actually constructed non-empty gate, prefix-trie allocation,
# cell of the prefix directory, and each gate considered in either pass.
counts = [0]*6
def wrap(name,idx,amount):
    old = getattr(rs,name)
    def wrapper(*args,**kw):
        counts[idx] += amount(*args,**kw)
        return old(*args,**kw)
    setattr(rs,name,wrapper)
def one(*a,**kw): return 1
def gates(nodes,*a): return len(nodes)
for i,key in enumerate(('Gate','inc','put','eval_all','stream_table','point')):
    wrap(key,i,one if i not in (3,4) else gates)

def reset():
    counts[:] = [0]*6

def probe(w):
    n=1<<w
    k=math.isqrt(n)
    # Two increasing runs. Sorting their union recursively merges two
    # sparse tries containing complementary parity classes.
    v=rs.Version.build(list(range(0,n,2))+list(range(1,n,2)),w)
    reset()
    for d in range(16):
        child=v.sort(0,n-d)
        assert child.root.h.n==n
    branch_gates=counts[0]
    collision=sum(((n//2-d)+(1<<h)-1)>>h for h in range(w) for d in range(16))
    rng=random.Random(20261212+w)
    a=list(range(n))
    rng.shuffle(a)
    v=rs.Version.build(a,w)
    peaks=[0]*6
    max_gates=0
    query=0
    for j in range(5*k):
        i=rng.randrange(n//4)
        e=n-rng.randrange(n//4)
        reset()
        if j%5==0:
            v=v.sort(i,e,bool(j%2))
        elif j%5==1:
            v=v.copy(n-e,i,e-i)
        elif j%5==2:
            v=v.reverse(i,e)
        elif j%5==3:
            v=v.clip(i,e,rng.randrange(n//4),n-1-rng.randrange(n//4))
        else:
            v=v.move(i,e,rng.randrange(n-e+i+1))
        peaks=[max(p,c) for p,c in zip(peaks,counts)]
        max_gates=max(max_gates,len(rs.order([v.root.h])))
        if j%k in (0,k//2,k-1):
            reset()
            v.quantile(n//5,4*n//5,n//3)
            query=max(query,counts[3])
    return [n,k,collision,branch_gates,max_gates,*peaks,query]

if __name__=='__main__':
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('n epoch collisions16 branch_gates16 peak_closure new_gates trie_nodes directory_cells eval_visits stream_visits point_calls quantile_eval'.split())
    for w in range(8,17,2):
        out.writerow(probe(w))
        sys.stdout.flush()
