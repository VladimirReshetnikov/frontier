"""Check the cyclic arc indexing against the signed Wirtinger adapter."""
from pathlib import Path
from random import Random
import json
from vendor.diagram import Diagram,DiagramError
from vendor.two_meridian import _model,_Budget,two_meridian_decide
from bridge import plan,formula
root=Path(__file__).resolve().parents[1]


def verify(D):
    p=plan(D)
    if not p['c']: return p
    _,_,n,rels=_model(D,_Budget(lambda:None,None,None))
    order=[x//4 for x in D.traversal() if x%2==0]
    names=[rels[j][2] for j in order]
    assert sorted(names)==list(range(n))
    for i,j in enumerate(p['over']):
        gate=order[(i+1)%n]
        assert rels[gate][:3]==(names[j],names[i],names[(i+1)%n])
    assert sum(l for i,l in p['segments'])==n
    smt=formula(D)
    assert smt.count('(define-fun')==4*n
    assert smt.count('(declare-const')==3*(len(p['seeds'])-1)
    assert smt.count('(')==smt.count(')')
    return p


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    corpus=json.loads((root/'results'/'corpus.json').read_text())
    for path in sorted((root/'examples').glob('*.json')):
        D=Diagram.from_json(json.loads(path.read_text()))
        p=verify(D)
        s=two_meridian_decide(D,seconds=None,max_work=None,max_attempts=None)['status']
        assert s=='INCONCLUSIVE' or s==corpus[path.stem]['verdict']
        print(path.stem,p['c'],p['b'],p['L'],len(p['seeds']),s)
    rng=Random(9582)
    tested=extra=0
    while tested<500:
        n=rng.randint(2,6)
        w=[rng.choice([1,-1])*rng.randrange(1,n) for _ in range(rng.randrange(2,24))]
        try: D=Diagram.from_braid(n,w)
        except DiagramError: continue
        p=verify(D)
        extra+=int(len(p['seeds'])>p['b'])
        tested+=1
    print('Verified cyclic indexing and checkpoint spacing:',tested)
    print('Random cases needing extra marks:',extra)
