#!/usr/bin/env python3
"""Independent interpolation and full-expansion box audit; no primary imports.

The polynomial evaluations are reconstructed directly by sharp_interpolation.
This file independently checks every box domain and vertex expression against
its expanded formula, including all parameter identities and strict margins.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import json
from sharp_interpolation import audit_envelope,audit_pair
HERE=Path(__file__).resolve().parent

def audit(parameters=None, certificate=None, output=None):
 if not __debug__:raise RuntimeError('Assertions must remain enabled; do not use python -O')
 parameters=Path(parameters) if parameters else HERE/'parameters.json'
 certificate=Path(certificate) if certificate else HERE/'boxes_certificate.json'
 cfg=json.loads(parameters.read_text());data=json.loads(certificate.read_text())
 assert data['parameters']==cfg and data['status']=='PASS'
 p={k:F(v) for k,v in cfg.items() if isinstance(v,str)}
 theta,beta,E,e,d,dL,dS,A,b,C,k,ell,u=[p[x] for x in ['theta','beta','E','e','d','dL','dS','A','b','C','k','ell','u']]
 assert 0<dS<dL<d<e<=E and ell>d>0 and A-b*d>0 and C-k*d>0
 ep,env=audit_envelope(data['envelope'])
 for name in ['beta','E','e','d','A','b','ell','u']:assert ep[name]==p[name]
 pp,pair=audit_pair(data['pair'],ep)
 assert pp['C']==C and pp['k']==k
 boxes=[]
 expected=[('all_depths_small',(d-dL,)*4),('largest_depth_large',(d-dS,F(0),F(0),F(0)))]
 assert len(data['boxes'])==2
 for (name,lower),rec in zip(expected,data['boxes']):
  assert rec['name']==name and list(map(F,rec['lower']))==list(lower)
  domain=list(product(*[(v,d) for v in lower]));assert len(rec['vertices'])==len(domain)==16
  margins=[]
  for delta,record in zip(domain,rec['vertices']):
   assert list(map(F,record['delta']))==list(delta)
   row=[]
   for i in range(4):
    j,h,l=[n for n in range(4) if n!=i]
    linear=(C-k*delta[i])*(delta[j]+delta[h]+delta[l])
    quadratic=(ell-d)*(delta[j]*delta[h]+delta[j]*delta[l]+delta[h]*delta[l])
    cubic=delta[j]*delta[h]*delta[l]
    row.append(A-b*delta[i]+linear+quadratic+cubic)
   assert all(x>0 for x in row) and row==list(map(F,record['U']))
   margin=16*row[0]*row[1]*row[2]*row[3]-theta**4
   assert margin>0 and margin==F(record['margin']);margins.append(margin)
  assert min(margins)==F(rec['minimum_margin'])
  # Rational lower bounds displayed in the paper; these are additional
  # consequences of the exact vertex comparisons, never acceptance tolerances.
  floor=F(1648,10**6) if name=='all_depths_small' else F(2624,10**6)
  assert min(margins)>floor
  boxes.append({'name':name,'vertices':16,'minimum_margin':str(min(margins)),'display_lower_bound':str(floor)})
 result={'status':'PASS','scope':'Independent polynomial interpolation and all 32 full-expansion vertices. Finite theorem and dual geometry are separate.','envelope':env,'pair':pair,'boxes':boxes}
 out=Path(output) if output else HERE/'boxes_independent_audit.json'
 out.write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(result,indent=2))
 return result

if __name__=='__main__':
 import argparse
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--parameters',type=Path,default=HERE/'parameters.json')
 parser.add_argument('--certificate',type=Path,default=HERE/'boxes_certificate.json')
 parser.add_argument('--output',type=Path,default=HERE/'boxes_independent_audit.json')
 args=parser.parse_args();audit(args.parameters,args.certificate,args.output)
