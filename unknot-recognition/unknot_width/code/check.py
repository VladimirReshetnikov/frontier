"""Standalone replay of field witnesses and checks of the saturation engine."""
import json
from pathlib import Path
from random import Random
from width import Diagram, Table, solve,over_arcs,fox
from actions import verify
from recognize import attempt,sparse

base=Path(__file__).resolve().parent.parent

def read(p):
    return json.loads(p.read_text())

def check_action(d,payload):
    """Recompute arc partition from PD, and check PSL multiplication directly."""
    p,vals=payload["p"],payload["matrices"]
    assert type(p)==int and p>2 and all(p%j for j in range(2,p))
    assert len(vals)==d.crossings
    def product(A,B):
        return [(A[2*i]*B[j]+A[2*i+1]*B[2+j])%p for i in range(2) for j in range(2)]
    def same(a,b):
        return a==b or all((x+y)%p==0 for x,y in zip(a,b))
    for a in vals:
        assert len(a)==4 and all(type(x)==int and 0<=x<p for x in a)
        assert (a[0]*a[3]-a[1]*a[2])%p==1 and (a[0]+a[3])%p==0
    assert any(not same(a,vals[0]) for a in vals)
    pair={}
    for j,row in enumerate(d.pd):
        for k,e in enumerate(row):
            pair.setdefault(e,[]).append(4*j+k)
    follow={}
    for x,y in pair.values():
        follow[x]=y
        follow[y]=x
    x=0
    arc=-1
    lab={}
    for _ in range(2*d.crossings):
        if x%2==0:
            arc+=1
        y=x^2
        lab[y]=lab[follow[y]]=arc
        x=follow[y]
    assert x==0 and arc+1==len(vals)
    for i in range(d.crossings):
        a,b,c,e=(vals[lab[4*i+j]] for j in range(4))
        assert b==e and same(product(a,b),product(b,c))

def check_cost(t,plan):
    bound,roots,proof=plan
    memo={0:0,**{x:1 for x in roots}}
    def price(x,trail):
        if x in memo:
            return memo[x]
        assert x not in trail
        instruction=proof[x]
        if instruction[0]=='inv':
            assert t.rev[instruction[1]]==x
        else:
            assert t.mul[tuple(instruction[1:])]==x
        memo[x]=sum(price(y,trail|{x}) for y in instruction[1:])
        return memo[x]
    assert max(price(x,set()) for x in t.reps)==bound

def run():
    corpus=read(base/'results/corpus.json')
    hits=0
    for path in sorted((base/'examples').glob('*.json')):
        d=Diagram.from_json(read(path))
        record=corpus[path.stem]
        ans=solve(d)
        assert attempt(d,2,3,2000000)['verdict']==record['verdict']
        if d.crossings:
            # The sparse method must never return a false positive.
            from fold import fold
            from ladder import ladder
            v=over_arcs(d)
            if record['verdict']=='KNOTTED':
                assert fold(v,3,500)[-1][0]>1 and ladder(v)[0]>1
        if 'action' in record:
            wit=read(base/'results'/(path.stem+'_action.json'))
            assert verify(d,wit)
            check_action(d,wit)
            assert not verify(d,{'p':wit['p'],'matrices':[wit['matrices'][0]]*d.crossings})
            t=Table(over_arcs(d),2)
            plan=t.best(3)
            check_cost(t,plan)
            assert t.formula(plan)==(base/'results'/(path.stem+'.smt2')).read_text()
            hits+=1
        else:
            assert ans==record
    print(hits,'independently replayed projective witnesses')
    examples=read(base/'results/generated.json')
    for r in examples:
        d=Diagram.from_braid(r['strands'],r['word'])
        a=over_arcs(d)
        t=Table(a,2)
        assert fox(a)==1 and len(t.reps)==r['w2']
        if r['w2']>1:
            z=Table(a,3)
            assert len(z.reps)==r['w3']==1
            plan=t.best(2)
            if 'two_cost' in r:
                check_cost(t,plan)
                assert plan[0]==r['two_cost']
            else:
                assert plan is None
    print(len(examples),'generated cases replayed')
    # A complete small action at each of these widths.
    for name,w,size in [('trefoil',2,6),('figure_eight',3,10),('grid_determinant_one_knot',4,240)]:
        d=Diagram.from_json(read(base/'examples'/(name+'.json')))
        assert Table(over_arcs(d),w).finite_witness()==size
    print('Right actions verified at degrees 6, 10 and 240')
if __name__=='__main__':
    if not __debug__: raise SystemExit('Run with assertions enabled')
    run()
