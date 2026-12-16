"""Run the bounded search, including the optional small projective actions."""
from width import *
from actions import trial
from fold import fold
from ladder import ladder

def sparse(dgm):
    a=over_arcs(dgm)
    if not a:
        return dict(c=0,verdict='UNKNOT',reason='circle')
    ans={'c':len(a),'verdict':'INCONCLUSIVE'}
    for key,depth,cap,ext in [('star',10,10000,0),('extended',9,38000,4)]:
        ans[key]=fold(a,depth,cap,extend=ext)
        if ans[key][-1][0]==1:
            return dict(ans,verdict='UNKNOT',reason=key)
    if len(a)<=45:
        ans['ladder']=ladder(a)
        if ans['ladder'][0]==1:
            return dict(ans,verdict='UNKNOT',reason='ladder')
    return ans

def attempt(dgm,w,k,limit):
    record=solve(dgm,w,min(2,k),limit)
    if record['verdict']!='INCONCLUSIVE' or 'words' not in record:
        return record
    table=Table(over_arcs(dgm),w,limit)
    for r in range(3,min(k,len(table.reps))+1):
        plan=table.best(r)
        if plan:
            action=trial(dgm,table,plan)
            record.update(seeds=[a-1 for a in plan[1]],leaves=plan[0])
            if action:
                record.update(verdict='KNOTTED',reason='projective matrices',action=action)
            break
    return record

if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('-w','--width',default=2,type=int)
    parser.add_argument('-k','--seeds',default=3,type=int)
    parser.add_argument('--limit',default=2_000_000,type=int)
    parser.add_argument('--case',help='Select an entry in hard_pd.json')
    parser.add_argument('--sparse',action='store_true',help='Use the bounded star and ladder tests only')
    args=parser.parse_args()
    data=json.loads(args.input.read_text())
    d=Diagram.from_json(data[args.case] if args.case else data)
    result=sparse(d) if args.sparse else attempt(d,args.width,args.seeds,args.limit)
    print(json.dumps(result,indent=2))
