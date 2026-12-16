"""Generate the reproducibility packet. Run with python code/study.py."""
from width import *
from actions import trial,verify
from challenge import sample
from random import Random
from collections import Counter
import hashlib

base=Path(__file__).resolve().parent.parent
out=base/'results'
out.mkdir(exist_ok=True)
def save(name,obj):
    (out/name).write_text(json.dumps(obj,indent=2)+'\n')


def corpus():
    results={}
    for path in sorted((base/'examples').glob('*.json')):
        d=Diagram.from_json(json.loads(path.read_text()))
        ans=solve(d)
        if ans['verdict']=='INCONCLUSIVE':
            t=Table(over_arcs(d),2)
            plan=t.best(3)
            assert plan
            wit=trial(d,t,plan)
            assert wit and verify(d,wit)
            ans.update(seeds=[i-1 for i in plan[1]],leaves=plan[0],action=wit,
                verdict='KNOTTED',reason='projective matrices')
            save(path.stem+'_action.json',wit)
            (out/(path.stem+'.smt2')).write_text(t.formula(plan))
            z=Table(over_arcs(d),3)
            ans['leaves3']=z.best(3)[0]
        print(path.stem,ans['verdict'],ans['reason'])
        results[path.stem]=ans
    save('corpus.json',results)
    return results

def generated():
    rng=Random(9401)
    counts=Counter()
    records=[]
    for i in range(1000):
        m=rng.randrange(3,8)
        word=sample(rng,m)
        d=Diagram.from_braid(m,word)
        a=over_arcs(d)
        assert fox(a)==1
        t=Table(a,2)
        z={'i':i,'strands':m,'word':word,'b':len(set(a)),'w2':len(t.reps)}
        if len(t.reps)==1:
            counts['equal2']+=1
        else:
            plan=t.best(2)
            if plan:
                z['two_cost']=plan[0]
                counts['extra2']+=1
            else:
                counts['fail2']+=1
            u=Table(a,3)
            z['w3']=len(u.reps)
            z['rounds3']=u.rounds
            counts['equal3_after_failure']+=len(u.reps)==1
        records.append(z)
    save('generated.json',records)
    print(counts,min(len(x['word']) for x in records),max(len(x['word']) for x in records))
    save('summary.json',dict(counts))
if __name__=='__main__':
    if not __debug__: raise SystemExit('Run with assertions enabled')
    corpus()
    generated()
