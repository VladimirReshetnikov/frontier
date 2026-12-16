"""Exact sharp-envelope, pair and full-expansion amplification on two boxes."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product,combinations
import json,sys
CODE=Path(__file__).resolve().parent
sys.path.insert(0,str(CODE))
from sharp_polynomials import certify_envelope,certify_pair
from sharp_interpolation import audit_envelope,audit_pair

def verify(inp=None, output=None):
 if not __debug__: raise RuntimeError("Assertions must remain enabled; do not use python -O")
 if inp is None: inp=CODE/"parameters.json"
 inp=Path(inp);cfg=json.loads(inp.read_text());p={k:F(v) for k,v in cfg.items() if isinstance(v,str)}
 theta,beta,E,e,d,dL,dS,A,b,C,k,ell,u=[p[x] for x in ['theta','beta','E','e','d','dL','dS','A','b','C','k','ell','u']]
 assert 0<dS<dL<d<e<=E and A-b*d>0 and C-k*d>0 and ell>d
 env=certify_envelope(beta,E,e,d,A,b,ell,u)
 ep,ind_env=audit_envelope(env)
 pair=certify_pair(beta,e,d,A,b,C,k)
 pp,ind_pair=audit_pair(pair,ep)
 results={'parameters':cfg,'envelope':env,'pair':pair,'independent_envelope':ind_env,'independent_pair':ind_pair,'boxes':[]}
 for name,lower in [('all_depths_small',[d-dL]*4),('largest_depth_large',[d-dS,F(0),F(0),F(0)])]:
  vertices=[];minimum=None
  for v in product(*[(x,d) for x in lower]):
   U=[]
   for i in range(4):
    other=[v[j] for j in range(4) if j!=i]
    quad=sum(x*y for x,y in combinations(other,2))
    cubic=other[0]*other[1]*other[2]
    U.append(A-b*v[i]+(C-k*v[i])*sum(other)+(ell-d)*quad+cubic)
   prodU=U[0]*U[1]*U[2]*U[3]
   assert all(x>0 for x in U)
   margin=16*prodU-theta**4
   assert margin>0,(name,list(map(float,v)),float(margin))
   minimum=margin if minimum is None else min(minimum,margin)
   vertices.append({'delta':list(map(str,v)),'U':list(map(str,U)),'margin':str(margin)})
  rec={'name':name,'lower':list(map(str,lower)),'vertices':vertices,'minimum_margin':str(minimum)}
  results['boxes'].append(rec)
  print(inp.name,name,'vertices',len(vertices),'minmargin',float(minimum),'minimum_corner_gain',(float(theta**4+minimum))**.25-float(theta),flush=True)
 results['status']='PASS'
 out=Path(output) if output is not None else CODE/'boxes_certificate.json'
 out.write_text(json.dumps(results,indent=2)+'\n')
 print('PASS',inp.name,'envelope_cells',[x['leaf_count'] for x in env['pieces']],'pair_cells',pair['leaf_count'],'output',out,flush=True)
 return results
if __name__=='__main__':
 import argparse
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--parameters',type=Path,default=CODE/'parameters.json')
 parser.add_argument('--output',type=Path,default=CODE/'boxes_certificate.json')
 args=parser.parse_args();verify(args.parameters,args.output)
