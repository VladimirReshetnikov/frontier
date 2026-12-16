"""Insert the two vector plots into an existing copy of the TeX source."""
from math import sqrt
from pathlib import Path
import csv
p=Path('rvachev_peaks.tex')
s=p.read_text()
def curve(color,pts):
    return f'\\draw[{color},line width=.84pt,line join=round] plot coordinates {{\n'+'\n'.join(' (%.6f,%.6f)'%(x,y) for x,y in pts)+'\n};'
with open('phase.csv') as f:
    rows=list(csv.reader(f))[1:]
    rows=[list(map(float,row)) for row in rows]
pgraph='\n'.join(curve(c,[(r[0],r[j]) for r in rows]) for j,c in [(1,'sea'),(2,'rust')])
a1=curve('sea,densely dashed',[(t/100,(t/100)**2) for t in range(100,174)])
a2=curve('rust',[(t/100,(t/100)**2) for t in range(101)]+[((2*z+1/sqrt(z))/3,(1/z+8*sqrt(z))/9) for z in [i/100 for i in range(101,351)] if (2*z+1/sqrt(z))/3<=2.5])
for key,lines in [('PHASE',pgraph),('RATE',a1+'\n'+a2)]:
    start='% '+key+'_CURVES'
    end='% END_'+key+'_CURVES'
    l=s.index(start)+len(start)
    r=s.index(end,l)+len(end) if end in s[l:] else l
    s=s[:l]+'\n'+lines+'\n'+end+s[r:]
p.write_text(s)
