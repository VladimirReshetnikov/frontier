"""Exact F2 Khovanov decisions with connected suffix and block gluing."""
import argparse
import json
from itertools import product
from pathlib import Path
from collections import Counter, defaultdict
from vendor.diagram import Diagram
from vendor.geometry import circles
from vendor.scan_reference import ScanComplex, identity


def tree_count(D):
    if not D.pd:
        return 1
    faces=D.faces()
    region={d:i for i,face in enumerate(faces) for d in face}
    black={region[0]}
    edges=[(region[4*j+x],region[4*j+x+2]) for j in range(D.crossings)
           for x in range(2)]
    while True:
        more={k for e in edges if black.intersection(e) for k in e}
        if more==black: break
        black=more
    ix={v:i for i,v in enumerate(sorted(black))}
    n=len(ix)-1
    M=[[0]*(n+1) for _ in ix]
    for a,b in edges:
        if a in ix:
            i,j=ix[a],ix[b]
            M[i][i]+=1
            M[j][j]+=1
            M[i][j]-=1
            M[j][i]-=1
    # Bareiss on a positive definite principal minor
    prev=1
    for i in range(n):
        pivot=M[i][i]
        assert pivot>0
        for j in range(i+1,n):
            for k in range(i+1,n):
                value=M[j][k]*pivot-M[j][i]*M[i][k]
                assert value%prev==0
                M[j][k]=value//prev
        prev=pivot
    return prev


def suffix_order(pd):
    # Small-instance heuristic. Grow a connected set backwards from each root.
    if not pd: return []
    candidates=[]
    for root in range(len(pd)):
        todo=set(range(len(pd)))
        boundary=set()
        path=[]
        widths=[]
        while todo:
            def score(j):
                edges={e for e,n in Counter(pd[j]).items() if n==1}
                return len(boundary^edges),j
            j=min((i for i in todo if boundary.intersection(pd[i])),key=score) if path else root
            todo.remove(j)
            for e in pd[j]: boundary.symmetric_difference_update({e})
            path.append(j)
            widths.append(len(boundary))
        candidates.append((max(widths),sum(widths),path[::-1]))
    return min(candidates)[2]


def scan(D,debug=False):
    pd=D.pd
    T=tree_count(D)
    order=suffix_order(pd)
    C=ScanComplex()
    sizes=[]
    for j in order:
        C.add_crossing(pd[j])
        sizes.append(len(C.objects))
        if debug: C.check_d_squared()
    rank=C.total_rank() if pd else 2
    assert max(sizes[:-1],default=0)<=T and rank<=2*T
    return dict(c=len(pd),trees=T,rank=rank,verdict='UNKNOT' if rank==2 else 'KNOTTED',
                order=order,sizes=sizes,peak_before=C.stats['max_objects_before_elimination'],
                width=C.stats['max_boundary'])


def components(sets):
    """Connected components of a family of sets under nonempty intersection."""
    groups=[]
    for s in sets:
        x=set(s)
        for i in reversed(range(len(groups))):
            if x & groups[i]: x.update(groups.pop(i))
        groups.append(x)
    return sorted((frozenset(g) for g in groups),key=min)


def bits(x):
    while x:
        b=x & -x
        yield b.bit_length()-1
        x^=b


def binary_rank(cols):
    piv={}
    for x in cols:
        while x:
            i=x.bit_length()
            if i not in piv:
                piv[i]=x
                break
            x^=piv[i]
    return len(piv)


def scalar_entries(disks,terms,src,dst):
    """Close a tuple of morphisms, all but one identities.
    Each disk is a set of labels. Two disks incident to one cut label
    glue along a single interval, even when their other labels coincide.
    """
    regions=components(disks)
    owner={e:i for i,g in enumerate(regions) for e in g}
    def loc(s): return owner[min(s)]
    r=len(regions)
    mult=Counter(loc(d) for d in disks)
    incoming=[sum(1<<j for j,a in enumerate(src) if loc(a)==i) for i in range(r)]
    outgoing=[sum(1<<j for j,a in enumerate(dst) if loc(a)==i) for i in range(r)]
    for i,g in enumerate(regions):
        chi=mult[i]-len(g)
        defect=2-chi-incoming[i].bit_count()-outgoing[i].bit_count()
        assert defect>=0 and defect%2==0
        if defect: return
    for term in terms:
        dots=Counter(loc(d) for d in term)
        for j in range(1<<len(src)):
            choices=[]
            for i in range(r):
                need=1-dots[i]-(j & incoming[i]).bit_count()
                y=outgoing[i]
                if need==0: choices.append([y])
                elif need==1: choices.append([y^(1<<k) for k in bits(y)])
                else: break
            else:
                for masks in product(*choices):
                    yield j,sum(masks)


def blocks(D,groups,debug=False):
    """Assemble sparse columns using a given nontrivial crossing partition."""
    assert len(groups)>1 and all(groups)
    assert sorted(j for g in groups for j in g)==list(range(D.crossings))
    parts=[]
    for group in groups:
        p=ScanComplex()
        for i in group: p.add_crossing(D.pd[i])
        if debug: p.check_d_squared()
        parts.append(p)
    K=sum(len(p.points) for p in parts)//2
    T=tree_count(D)
    data={}
    N=0
    for a in product(*(p.objects for p in parts)):
        loops=components(pair for p,j in zip(parts,a) for pair in p.objects[j].matching)
        data[a]=(N,loops)
        N+=1<<len(loops)
    cols=[0]*N
    for a,(start,src) in data.items():
        for i,p in enumerate(parts):
            for target,m in p.out[a[i]].items():
                b=a[:i]+(target,)+a[i+1:]
                end,dst=data[b]
                disks=[]
                for q,j,k in zip(parts,a,b):
                    disks.extend(set(circles(q.objects[j].matching,q.objects[k].matching).values()))
                for j,k in scalar_entries(disks,m,src,dst):
                    cols[start+j]^=1<<(end+k)
    if debug:
        for col in cols:
            out=0
            for i in bits(col): out^=cols[i]
            assert out==0
    from math import comb
    assert N <= (1<<K)*T*sum(comb(D.crossings,i) for i in range(min(D.crossings+1,K)))
    profile=dict(block_sizes=list(map(len,groups)),cut=K,local=[len(p.objects) for p in parts],
                 N=N,nnz=sum(col.bit_count() for col in cols))
    return cols,profile


def partition(order,r):
    return [order[i:i+r] for i in range(0,len(order),r)]


def run(D,r=0,debug=False,krylov=False,seed=None):
    result=scan(D,debug)
    if r and D.crossings>r:
        cols,profile=blocks(D,partition(result['order'],r),debug)
        profile['rank']=len(cols)-2*binary_rank(cols)
        if result['rank']!=profile['rank']: raise ArithmeticError("block mismatch")
        if krylov:
            from krylov import decide
            profile['krylov']=decide(cols,seed)
            if result['verdict']!=profile['krylov']['verdict']: raise ArithmeticError("rank mismatch")
        result['blocks']=profile
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--block',type=int,default=0,help='also test groups of this many crossings')
    parser.add_argument('--debug',action='store_true',help='check square-zero identities')
    parser.add_argument('--krylov',action='store_true',help='also run the randomized exact test on block columns')
    args=parser.parse_args()
    if args.block<0 or (args.krylov and args.block<1): parser.error('supply a positive --block size')
    print(json.dumps(run(Diagram.from_json(json.loads(args.input.read_text())),args.block,args.debug,args.krylov),indent=2))
