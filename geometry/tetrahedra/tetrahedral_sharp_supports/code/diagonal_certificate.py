#!/usr/bin/env python3
"""Exact one-dimensional certificate for a tilted-support diagonal bound.
All acceptance uses rational arithmetic. Numerical optimization is not imported.
"""
from fractions import Fraction as F
from math import comb
import json
from pathlib import Path

def add(a,b):
 c=[F(0)]*max(len(a),len(b))
 for i,x in enumerate(a):c[i]+=x
 for i,x in enumerate(b):c[i]+=x
 while len(c)>1 and c[-1]==0:c.pop()
 return c

def scale(a,x):return [x*v for v in a]
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c

def bernstein(p,lo,hi):
 n=len(p)-1
 q=[sum((p[j]*comb(j,i)*lo**(j-i)*(hi-lo)**i for j in range(i,n+1)),F(0)) for i in range(n+1)]
 return [sum((q[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)),F(0)) for i in range(n+1)]

def certify(beta,e,d,M,ell,u,theta=None):
 beta,e,d,M,ell,u=map(F,(beta,e,d,M,ell,u))
 assert beta>0 and 0<d<e and 0<ell<1 and u>1+e/3
 L=3+e;s=L-d;q=e-d;k=3-beta*d;v=L-M;D=(1+beta*s/3)**3-beta**3
 checks={}
 def ck(key,x):
  checks[key]=x
  assert x>0,(key,str(x),float(x))
 def ratio(p):
  a=(s-p)/2
  return (1+beta*s/3)**3*p*a*a/((1+beta*p)*(1+beta*a)**2)
 ck('coordinate_upper_below_sum',s-u)
 ck('actual_contact_cap_order_low',3-M)
 ck('actual_contact_cap_order_high',2*M-L)
 if theta is not None: ck('actual_contact_coordinate_cap',M*M-3*F(theta))
 ck('lower_coordinate_barrier',1-ratio(ell))
 ck('upper_coordinate_barrier',1-ratio(u))
 # p2 is the middle coordinate, hence p2 >= (s_original-p1)/2 >= (3-u)/2.
 middle_lower=max(ell,(3-u)/2)
 ck('normalization_tangent_monotonicity',M*middle_lower-u*u)
 ck('positive_tangent_denominator',k*s/3-M)
 ck('positive_transformed_denominator',D*s/3-beta*beta)
 # H(t)=2vt-(s-t)(kt-M), derivative increasing because k>0.
 ck('positive_k',k)
 H=add([F(0),2*v],scale(mul([s,-1],[-M,k]),-1))
 ck('B_above_half_at_upper',sum(x*u**i for i,x in enumerate(H)))
 ck('H_decreasing_through_upper',-(H[1]+2*H[2]*u))
 # N(t) is product-constraint lower bound minus tangent-allowed product.
 R=[-M,k];T=[F(0),F(1)];sv=[s,-1]
 numerator=add([1+beta*s],scale(mul(T,sv),beta*beta))
 N=add(mul(numerator,mul(R,R)),scale(mul([-beta*beta,D],mul(scale(T,v),add(mul(sv,R),scale(T,-v)))),-1))
 assert len(N)==5
 records=[]
 def cell(lo,hi,depth=0):
  assert lo<hi
  b=bernstein(N,lo,hi)
  if min(b)<=0:
   assert depth<25,('unproved',lo,hi,min(b))
   mid=(lo+hi)/2
   cell(lo,mid,depth+1);cell(mid,hi,depth+1)
  else:
   records.append({'lo':str(lo),'hi':str(hi),'bernstein':[str(x) for x in b]})
 cell(s/3,u)
 assert F(records[0]['lo'])==s/3 and F(records[-1]['hi'])==u
 for a,b in zip(records,records[1:]):assert a['hi']==b['lo']
 return {'status':'PASS','parameters':dict(zip(['beta','e','d','M','ell','u'],map(str,[beta,e,d,M,ell,u]))),'checks':{k:str(v) for k,v in checks.items()},'polynomial':[str(x) for x in N],'cells':records,'cell_count':len(records),'minimum_bernstein':str(min(F(x) for r in records for x in r['bernstein']))}

if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--params',type=Path);p.add_argument('--output',type=Path)
 a=p.parse_args()
 params={'beta':'11/4','e':'6827/100000','d':'15479/250000','M':'277/125','ell':'2177/2500','u':'5707/5000','theta':'204527/125000'}
 if a.params:params=json.loads(a.params.read_text())
 result=certify(**params)
 if a.output:a.output.write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({k:v for k,v in result.items() if k!='cells'},indent=2))
