#!/usr/bin/env python3
"""Independent exact audit of all depth-profile analytic certificates.

Imports only independent evaluators. No numerical optimizer, primary polynomial
code, or primary diagonal routine is imported. All acceptance decisions are
rational. Polynomial identities are recovered from direct formula evaluations
in the Bernstein basis with verified degree bounds and complete interval cover.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse,json,hashlib
from sharp_independent import audit_envelope,audit_pair,audit_vertices


def diagonal_record(rec):
 def val(x):return F(x['rational'])
 beta,e,d,ell,u=[val(rec[k]) for k in ['beta','e','d','ell','u']]
 p=[val(x) for x in rec['p0']];w=[val(x) for x in rec['weights']]
 L=3+e;mu=val(rec['mu']);nu=val(rec['nu'])
 assert beta>0 and 0<d<e and 0<mu<ell and nu>0
 assert ell>0 and ell<L/3<u<L and sum(w)==L and min(w)>=0 and min(p)>0
 for t in [ell,u]:
  y=(L-t)/2
  assert (1+beta*L/3)**3*t*y*y < (1+beta*t)*(1+beta*y)**2
 errors=[1-mu*wj/pj**2-nu/(pj*(1+beta*pj)) for pj,wj in zip(p,w)]
 eta=sum(min(err*(ell-pj),err*(u-pj)) for err,pj in zip(errors,p))
 C=sum(p)+mu*sum(wj/pj for wj,pj in zip(w,p))+eta-(L-d)-mu*(3-beta*d)
 T=F(1)
 for pj in p:T*=(1+beta*pj)/pj
 T/=(1+beta*(L-d)/3)**3
 margin=C+nu*(1-1/T)
 assert margin>0 and margin==val(rec['margin'])
 assert C==val(rec['C']) and T==val(rec['T']) and eta==val(rec['correction'])
 return {'status':'PASS','margin':str(margin)}


def audit(cfg):
 if not __debug__:raise RuntimeError("Assertions are required; do not use Python -O.")
 beta,e,theta,theta0,D0=[F(cfg[k]) for k in ['beta','e','theta','theta0','D0']]
 assert beta>0 and 0<e<F(7,100)
 assert F(1)<theta0<theta<F(5,3)
 assert theta>F(82029,50000)
 Gamma=2+e;L=3+e
 assert theta==F(2,3)+(theta0-F(2,3))*Gamma/D0
 assert cfg['interval_count']==len(cfg['cases'])
 previous=F(1,2);reports=[]
 numbers={'profiles':0,'dual_certificates':0,'envelope_intervals':0,'pair_intervals':0,
          'envelope_coefficients':0,'pair_coefficients':0,'vertices':0}
 val=lambda x:F(x['rational'])
 for i,row in enumerate(cfg['cases']):
  lo,hi,M,Ms,m,raw=[F(row[k]) for k in ['lo','hi','M','MS','m','raw_lower']]
  assert lo==previous and lo<hi
  previous=hi
  # Common cap: z_j<=1, or the universal elementary corner depth cap.
  assert M>=1+hi or M*M>=3*theta
  assert 0<M<3 and 2*M>L
  c=lambda a:min(F(1),theta/(1+a))
  upper=min(Gamma/2+c(Gamma/2),hi+c(hi),Gamma-lo+c(lo))
  assert Ms>=upper and 0<Ms<3 and 2*Ms>L
  # Each item is a proved contact-coordinate lower bound. Taking the
  # maximum and subsequently relaxing downward is valid.
  raw_expected=max(F(0),F(5,3)-theta,1+lo-theta,1+lo-2*c(lo),3-2*hi-theta)
  assert raw==raw_expected and 0<=m<=raw
  # Feasibility throughout L' in [3,L] follows from these affine endpoints.
  for LL in [F(3),L]:
   assert 0<=LL-M<=M
   assert 0<=m<=LL-Ms-m<=Ms
  results={'interval':[str(lo),str(hi)],'cap_upper_bound':str(upper),'special_lower_bound':str(raw)}
  for tag,cap,lower in [('uniform',M,F(0)),('special',Ms,m)]:
   record=row[tag]
   assert val(record['beta'])==beta and val(record['e'])==e
   assert val(record['M'])==cap
   assert [val(x) for x in record['weights']]==[cap,L-cap-lower,lower]
   results[tag]=diagonal_record(record)
  d,ds=val(row['uniform']['d']),val(row['special']['d'])
  assert 0<ds<d<e
  ep,er=audit_envelope(row['sharp']['envelope'])
  assert ep['beta']==beta and ep['e']==e and ep['d']==d
  for k,v in row['envelope'].items():assert ep[k]==F(v)
  pp,pr=audit_pair(row['sharp']['pair'],ep)
  vr=audit_vertices(row['sharp']['vertices'],pp)
  assert F(row['accepted_pair']['C'])==pp['C'] and F(row['accepted_pair']['k'])==pp['k']
  prs=[pr]
  vp=row['sharp']['vertices']['params']
  assert F(vp['theta'])==theta and F(vp['d'])==d and F(vp['d0'])==ds
  results.update(envelope=er,pairs=prs,vertices=vr)
  numbers['profiles']+=1;numbers['dual_certificates']+=2
  numbers['envelope_intervals']+=sum(p['cells'] for p in er['pieces'])
  numbers['pair_intervals']+=sum(p['cells'] for p in prs)
  numbers['envelope_coefficients']+=sum(p['nonnegative_coefficients'] for p in er['pieces'])
  numbers['pair_coefficients']+=sum(p['nonnegative_coefficients'] for p in prs)
  numbers['vertices']+=vr['vertices']
  reports.append(results)
 assert (1+previous)**2>3*theta # encompasses the universal maximum depth cap
 assert cfg['cases'][0]['lo']=='1/2'
 minimum=min(F(x['vertices']['minimum_margin']) for x in reports)
 index=next(i for i,x in enumerate(reports) if F(x['vertices']['minimum_margin'])==minimum)
 return {'status':'PASS','scope':'All real-depth profile cover, exact cap provenance, duals, shifted envelopes, pair estimates, and complete vertex products. Finite contact theorem is separate.',
         'theta':str(theta),'e':str(e),'counts':numbers,
         'minimum_vertex_margin':str(minimum),'minimum_vertex_margin_display':float(minimum),
         'minimum_vertex_case':index,'profiles':reports}

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('certificate',type=Path);p.add_argument('--output',type=Path)
 a=p.parse_args();data=a.certificate.read_bytes();result=audit(json.loads(data))
 result['certificate_sha256']=hashlib.sha256(data).hexdigest()
 if a.output:a.output.write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({k:v for k,v in result.items() if k!='profiles'},indent=2))
