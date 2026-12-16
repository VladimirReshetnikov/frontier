#!/usr/bin/env python3
"""Independent exact audit of sharp-envelope, affine-pair and vertex certificates.

No primary checker is imported. Direct rational formula evaluations recover each
Bernstein vector by interpolation. Extra nodes up to the proved formula degree
also check the identity when leading coefficients cancel in the primary output.
Every comparison is exact; continuous-domain acceptance follows from the checked
polynomial identities and nonnegative Bernstein coefficients.
"""
from fractions import Fraction as F
from math import comb
from itertools import product
from pathlib import Path
import argparse,json,hashlib


def solve(a,b):
 n=len(b);rows=[list(row)+[x] for row,x in zip(a,b)]
 for i in range(n):
  pivot=next(j for j in range(i,n) if rows[j][i])
  rows[i],rows[pivot]=rows[pivot],rows[i]
  v=rows[i][i];rows[i]=[x/v for x in rows[i]]
  for j in range(n):
   if i!=j and rows[j][i]:
    v=rows[j][i];rows[j]=[x-v*y for x,y in zip(rows[j],rows[i])]
 return [row[-1] for row in rows]


def audit_polynomial_records(record,lo,hi,evaluate,degrees):
 assert set(record['power'])==set(degrees)
 prev=lo;count=0;least=None
 for cell in record['cells']:
  a=F(cell['lo']);z=F(cell['hi']);assert a==prev and a<z<=hi
  assert set(cell['bernstein'])==set(degrees)
  for key,maxdeg in degrees.items():
   actual=list(map(F,cell['bernstein'][key]));n=len(actual)-1
   assert 0<=n<=maxdeg and len(record['power'][key])==n+1
   assert all(x>=0 for x in actual)
   def bvalue(t):
    return sum(F(comb(n,j))*t**j*(1-t)**(n-j)*actual[j] for j in range(n+1))
   # Interpolate the direct displayed rational formula in degree n.
   if n:
    nodes=[F(j,n) for j in range(n+1)]
   else:nodes=[F(0)]
   matrix=[[F(comb(n,i))*t**i*(1-t)**(n-i) for i in range(n+1)] for t in nodes]
   values=[evaluate(a+(z-a)*t)[key] for t in nodes]
   recovered=solve(matrix,values)
   assert recovered==actual,(key,'interpolation mismatch')
   # The direct formula has degree at most maxdeg. Identity at maxdeg+1
   # distinct rational nodes is therefore an exact polynomial identity.
   nodes=[F(j,maxdeg) for j in range(maxdeg+1)] if maxdeg else [F(0)]
   for t in nodes:
    val=evaluate(a+(z-a)*t)[key]
    assert val==bvalue(t),(key,'degree-bound identity mismatch')
   # Independently also verify the recorded power representation, without
   # deriving any Bernstein coefficients from it.
   power=list(map(F,record['power'][key]))
   for t in nodes:
    g=a+(z-a)*t
    assert sum(x*g**j for j,x in enumerate(power))==evaluate(g)[key]
   count+=len(actual)
   m=min(actual);least=m if least is None else min(least,m)
  prev=z
 assert prev==hi and len(record['cells'])==record['leaf_count']
 return {'cells':len(record['cells']),'nonnegative_coefficients':count,'minimum_coefficient':str(least)}


def audit_envelope(cert):
 p={k:F(v) for k,v in cert['params'].items()}
 beta,E,e,d,A,b,ell,u=[p[k] for k in ['beta','E','e','d','A','b','ell','u']]
 q=e-d
 assert beta>0 and b>=0 and A>0 and 0<d<e<=E
 assert 0<q<E and p['q']==q and 0<d<ell<1 and 1+E/3<u<3+E
 for x in [ell,u]:
  s=3+E;y=(s-x)/2
  assert (1+beta*s/3)**3*x*y*y<(1+beta*x)*(1+beta*y)**2
 wbound=F(3,4)*(u-ell)**2
 assert wbound<1 and F(cert['global_variance_upper'])==wbound
 amin=(1+beta)*(1+2*beta)/2
 dmax=(1+beta*(1+E/3))**3-beta**3
 monotonicity=24*amin*amin-dmax*dmax
 assert monotonicity>0 and F(cert['monotonicity_margin'])==monotonicity
 assert beta*beta-d*dmax>0
 degrees={'V':3,'U':5,'V_minus_U':5,'Z':9,'squared_margin':21}
 assert len(cert['pieces'])==2
 results=[]
 for i,(a,z) in enumerate([(F(0),q),(q,E)]):
  def evaluate(g):
   s=3+g;m=s/3;t=1+beta*m
   D=t**3-beta**3
   aa=(t**3*m-beta*beta*t)/2
   BB=t**3*(m**3-1)
   Q=s*s/3
   H=A if i==0 else A-b*(g-q)
   V=beta*beta-d*D
   U=2*(1+beta*s+beta*beta*Q+D*(-d*Q+d*d*s-d**3-H))
   Z=aa*U-BB*V
   return dict(V=V,U=U,V_minus_U=V-U,Z=Z,squared_margin=54*V*Z*Z-D*D*U**3)
  results.append(audit_polynomial_records(cert['pieces'][i],a,z,evaluate,degrees))
 return p,{'status':'PASS','pieces':results,'strict_V_margin':str(beta*beta-d*dmax)}


def audit_pair(cert,envelope_params):
 p={k:F(v) for k,v in cert['params'].items()}
 beta,e,d,A,b,C,k,q=[p[x] for x in ['beta','e','d','A','b','C','k','q']]
 for name in ['beta','e','d','A','b','q']:assert p[name]==envelope_params[name]
 assert beta>0 and b>=0 and k>=0 and C>0 and q==e-d
 assert 0<d<e and C-k*d>0 and A-b*d>0
 def evaluate(delta):
  s=3+q+delta;c=C-k*delta;R=A-b*delta
  N=d*c+R;Y=s*c-N
  P=(c+beta*N)*(2*c+beta*Y)**2-(1+beta*s/3)**3*N*Y*Y
  return dict(positive_c=c,positive_row=R,above_mean=3*N-s*c,below_sum=Y,coordinate_barrier=P)
 degrees=dict(positive_c=1,positive_row=1,above_mean=2,below_sum=2,coordinate_barrier=8)
 result=audit_polynomial_records(cert,F(0),d,evaluate,degrees)
 result['status']='PASS'
 return p,result


def audit_vertices(cert,pair_params):
 p={k:F(v) for k,v in cert['params'].items()}
 for name in ['A','b','C','k','d']:assert p[name]==pair_params[name]
 theta,A,b,C,k,d,d0,delta=[p[x] for x in ['theta','A','b','C','k','d','d0','delta']]
 assert theta>0 and 0<=d0<d and delta==d-d0
 assert b>=0 and k>=0 and C-k*d>0 and A-b*d>0
 domain=list(product([delta,d],[F(0),d],[F(0),d],[F(0),d]))
 assert len(cert['vertices'])==16
 margins=[]
 for v,record in zip(domain,cert['vertices']):
  assert list(v)==list(map(F,record['vertex']))
  U=[]
  for i in range(4):
   others=sum(v[j] for j in range(4) if j!=i)
   U.append(A-b*v[i]+(C-k*v[i])*others)
  assert all(x>0 for x in U) and U==list(map(F,record['U']))
  productU=U[0]*U[1]*U[2]*U[3]
  margin=16*productU-theta**4
  assert margin>0 and margin==F(record['margin']);margins.append(margin)
 return {'status':'PASS','vertices':16,'minimum_margin':str(min(margins))}


def audit(cert):
 assert 'envelope' in cert
 ep,envelope=audit_envelope(cert['envelope'])
 out={'status':'PASS','envelope':envelope}
 if 'pair' in cert:
  pp,pair=audit_pair(cert['pair'],ep);out['pair']=pair
  out['vertices']=audit_vertices(cert['vertices'],pp)
 return out

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('certificate',type=Path);p.add_argument('--output',type=Path)
 a=p.parse_args();data=a.certificate.read_bytes();result=audit(json.loads(data))
 result['certificate_sha256']=hashlib.sha256(data).hexdigest()
 if a.output:a.output.write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(result,indent=2))
