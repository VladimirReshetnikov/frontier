"""Reproduce corpus and stress tests. Run from any directory."""
import json
from pathlib import Path
from random import Random
from itertools import product
from detect import Diagram, scan, components, blocks, binary_rank, bits, run
from vendor.diagram import DiagramError
from krylov import decide
root=Path(__file__).resolve().parents[1]


def raw(pd):
    # Direct unreduced enhanced states, without tangle operations
    if not pd: return 1,2
    n=len(pd)
    states={}
    cols=[]
    for s in range(1<<n):
        pairs=[]
        for i,(a,b,c,d) in enumerate(pd):
            pairs.extend(((a,d),(b,c)) if (s>>i)&1 else ((a,b),(c,d)))
        circles=components(pairs)
        states[s]=(len(cols),circles)
        cols.extend([0]*(1<<len(circles)))
    for s,(i,A) in states.items():
        for t in range(n):
            if s>>t&1: continue
            j,B=states[s|(1<<t)]
            fixed=[(u,B.index(x)) for u,x in enumerate(A) if x in B]
            left=[u for u,x in enumerate(A) if x not in B]
            right=[v for v,y in enumerate(B) if y not in A]
            assert (len(left),len(right)) in ((1,2),(2,1))
            for lab in range(1<<len(A)):
                bag=sum((lab>>u&1)<<v for u,v in fixed)
                total=sum(lab>>u&1 for u in left)
                for z in range(1<<len(right)):
                    if z.bit_count()==total+len(right)-1:
                        target=bag+sum(1<<right[w] for w in bits(z))
                        cols[i+lab]^=1<<(j+target)
    return sum(len(c)==1 for i,c in states.values()),len(cols)-2*binary_rank(cols)


def corpus():
    expected={'trefoil':6,'figure_eight':10,'grid_determinant_one_knot':14,
              'conway':66,'kinoshita_terasaka':66,'torus_3_5':14}
    out={}
    for p in sorted((root/'examples').glob('*.json')):
        D=Diagram.from_json(json.loads(p.read_text()))
        r=run(D,(D.crossings+1)//2,True,True,107)
        assert r['rank']==expected.get(p.stem,2)
        if D.crossings<=11:
            assert raw(D.pd)==(r['trees'],r['rank'])
        out[p.stem]=r
        print(p.stem,r['trees'],r['rank'],r.get('blocks',{}).get('krylov',{}),flush=True)
    (root/'results'/'corpus.json').write_text(json.dumps(out,indent=2)+'\n')


def stress():
    rng=Random(117)
    done=0
    while done<120:
        n=rng.randint(2,5)
        word=[rng.choice((-1,1))*rng.randint(1,n-1) for _ in range(rng.randint(2,7))]
        try: D=Diagram.from_braid(n,word)
        except DiagramError: continue
        if D.crossings<2: continue
        r=scan(D,True)
        assert raw(D.pd)==(r['trees'],r['rank'])
        p=r['order'][:]
        rng.shuffle(p)
        k=rng.randint(2,min(4,len(p)))
        col,_=blocks(D,[p[i::k] for i in range(k)],True)
        assert len(col)-2*binary_rank(col)==r['rank']
        if len(col)<=100:
            assert decide(col,done)['verdict']==r['verdict']
        done+=1
    print('Random braid closures with shuffled blocks:',done)
    for n in range(4,36,2):
        for d in range(0,n//2):
            A=[0]*(n-d)+[1<<i for i in range(d)]
            # conjugation by elementary transvections
            for _ in range(3*n):
                i,j=rng.sample(range(n),2)
                A=[x^((x>>j&1)<<i) for x in A]
                A[j]^=A[i]
            res=decide(A,1234+n+d)
            assert not res.get('fallback',False)
            assert (res['verdict']=='UNKNOT')==(2*d==n-2)
    print('Conjugated square-zero matrix cases: 152')
    for pd in [[[1,2,3,4]],[[1,2,1,2]],[[1,2,3,4],[3,4,1,2]]]:
        try: Diagram.from_pd(pd)
        except DiagramError: continue
        raise AssertionError(pd)
    print("Invalid input checks: 3")


if __name__=='__main__':
    if not __debug__: raise RuntimeError("Enable assertions")
    stress()
    corpus()
    print("All comparisons passed.")
