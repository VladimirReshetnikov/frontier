"""Compute paired medians and win counts, with no dependence on an upstream package."""
import csv,statistics,sys
from pathlib import Path
path=Path(sys.argv[1] if len(sys.argv)>1 else 'results')
for src in ('paired','assembly'):
    data=list(csv.DictReader((path/(src+'.csv')).open()))
    models=list(data[0])[5:]
    print(src,*models)
    groups=sorted(set((int(x['n']),x['trace']) if src=='paired' else (int(x['length']),'block') for x in data))
    for n,t in groups:
        selected=[x for x in data if (int(x['n'])==n and x['trace']==t if src=='paired' else int(x['length'])==n)]
        assert len(selected)==len({x['seed'] for x in selected})==7
        v=[round(statistics.median(float(x[k]) for x in selected),3) for k in models]
        print(n,t,*v)
        if src=='assembly':
            print('C1 wins',[(j,sum(float(x['C1'])<float(x[j]) for x in selected)) for j in ['APFT','DSD','SJ3','Ladder']])
        else:
            print('T1 wins',[(j,sum(float(x['T1'])<float(x[j]) for x in selected)) for j in ['APFT','SJ3','Ladder']])
