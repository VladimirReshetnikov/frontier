#!/usr/bin/env python3
"""Replay frozen depth-profile certificates using rational arithmetic only.

Python's standard library is sufficient. Numerical optimization belongs to
parameter discovery and is absent from this proof replay. Run with assertions
(the default); Python -O is deliberately rejected.
"""
from fractions import Fraction as F
from pathlib import Path
import json,argparse,hashlib
from full_product_diagonal import exact_certificate
from certify_sharp_envelope import certify_envelope,certify_pair,certify_vertices


def replay(cfg):
 if not __debug__:raise RuntimeError('Assertions are required; do not use Python -O.')
 beta,e,theta,theta0,D0=[F(cfg[k]) for k in ['beta','e','theta','theta0','D0']]
 L=3+e;Gamma=2+e
 assert 0<e<F(7,100) and 1<theta0<theta<F(5,3) and beta>0
 assert theta==F(2,3)+(theta0-F(2,3))*Gamma/D0
 rows=cfg['cases'];assert len(rows)==cfg['interval_count']
 previous=F(1,2);minimum=None;case_reports=[]
 val=lambda x:F(x['rational'])
 for i,row in enumerate(rows):
  lo,hi,M,Ms,m,raw=[F(row[k]) for k in ['lo','hi','M','MS','m','raw_lower']]
  assert lo==previous and lo<hi;previous=hi
  assert M>=1+hi or M*M>=3*theta
  cc=lambda a:min(F(1),theta/(1+a))
  assert Ms>=min(Gamma/2+cc(Gamma/2),hi+cc(hi),Gamma-lo+cc(lo))
  assert raw==max(F(0),F(5,3)-theta,1+lo-theta,1+lo-2*cc(lo),3-2*hi-theta)
  assert 0<=m<=raw
  for LL in [F(3),L]:
   assert 0<=LL-M<=M and 0<=m<=LL-Ms-m<=Ms
  dual_margins=[]
  for tag,cap,lower in [('uniform',M,F(0)),('special',Ms,m)]:
   rec=row[tag]
   assert val(rec['beta'])==beta and val(rec['e'])==e and val(rec['M'])==cap
   w=[val(x) for x in rec['weights']]
   assert w==[cap,L-cap-lower,lower]
   fresh=exact_certificate(beta,e,cap,val(rec['d']),[val(x) for x in rec['p0']],
                           ell=val(rec['ell']),u=val(rec['u']),weights=w)
   assert all(fresh['checks'].values())
   for key in ['mu','nu','T','C','correction','margin']:assert fresh[key]==val(rec[key])
   assert fresh['eps']==[val(x) for x in rec['eps']]
   dual_margins.append(str(fresh['margin']))
  d,ds=val(row['uniform']['d']),val(row['special']['d'])
  params={k:F(v) for k,v in row['envelope'].items()}
  assert params['beta']==beta and params['e']==e and params['d']==d and 0<ds<d<e
  ee=certify_envelope(*[params[k] for k in ['beta','E','e','d','A','b']])
  assert ee==row['sharp']['envelope']
  A,b=params['A'],params['b']
  C,k=map(F,[row['accepted_pair']['C'],row['accepted_pair']['k']])
  pp=certify_pair(beta,e,d,A,b,C,k)
  assert pp==row['sharp']['pair']
  vv=certify_vertices(theta,A,b,C,k,d,ds)
  assert vv==row['sharp']['vertices']
  mm=min(F(v['margin']) for v in vv['vertices'])
  minimum=mm if minimum is None else min(mm,minimum)
  case_reports.append({'case':i,'interval':[str(lo),str(hi)],'dual_margins':dual_margins,
                       'minimum_vertex_margin':str(mm),'envelope_cells':sum(p['leaf_count'] for p in ee['pieces']),
                       'pair_cells':pp['leaf_count'],'vertices':len(vv['vertices'])})
 assert (1+previous)**2>3*theta
 return {'status':'PASS','scope':'Frozen exact depth-profile analytic replay; the finite contact theorem is separate.',
         'theta':str(theta),'profiles':len(rows),'dual_certificates':2*len(rows),
         'envelope_cells':sum(r['envelope_cells'] for r in case_reports),
         'pair_cells':sum(r['pair_cells'] for r in case_reports),
         'vertices':sum(r['vertices'] for r in case_reports),
         'minimum_vertex_margin':str(minimum),'cases':case_reports}

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('certificate',type=Path);p.add_argument('--output',type=Path)
 a=p.parse_args();data=a.certificate.read_bytes();result=replay(json.loads(data))
 result['certificate_sha256']=hashlib.sha256(data).hexdigest()
 if a.output:a.output.write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({k:v for k,v in result.items() if k!='cases'},indent=2))
