"""Independent numerical stress tests. Run from anywhere with Python 3.10+."""
import json
from pathlib import Path
from width import Diagram,over_arcs,Table
from fold import fold
from ladder import ladder
base=Path(__file__).resolve().parent.parent
results={}
for name,rows in json.loads((base/'hard_pd.json').read_text()).items():
    d=Diagram.from_pd(rows)
    a=over_arcs(d)
    n=len(a)
    t=Table(a,2)
    r=dict(n=n,classes2=len(t.reps))
    steps=fold(a,10,10000)
    r["star"]=steps
    success=steps[-1][0]==1
    if not success:
        steps=fold(a,9,38000,extend=4)
        r["extended"]=steps
        success=steps[-1][0]==1
    if not success and n<=45:
        r["ladder"]=ladder(a)
        success=r["ladder"][0]==1
    r['status']='UNKNOT' if success else 'INCONCLUSIVE'
    results[name]=r
    print(name,n,r['classes2'],r['status'],len(r['star'])-1,len(r.get('extended',[]))-1,r.get('ladder'),flush=True)
(base/'results'/'benchmark.json').write_text(json.dumps(results,indent=2)+'\n')
