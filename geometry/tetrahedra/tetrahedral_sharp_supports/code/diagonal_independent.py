#!/usr/bin/env python3
"""Independent exact interpolation audit of a quartic diagonal certificate.
Uses direct rational evaluations of the obstruction, not the primary power basis.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json

def solve(a,b):
 n=len(b);a=[list(x)+[y] for x,y in zip(a,b)]
 for i in range(n):
  pivot=next(j for j in range(i,n) if a[j][i])
  a[i],a[pivot]=a[pivot],a[i]
  z=a[i][i];a[i]=[v/z for v in a[i]]
  for j in range(n):
   if j!=i:
    z=a[j][i];a[j]=[x-z*y for x,y in zip(a[j],a[i])]
 return [row[-1] for row in a]

def check(cert):
 p=cert['parameters'];beta,e,d,M,ell,u=[F(p[k]) for k in ['beta','e','d','M','ell','u']]
 L=3+e;s=L-d;k=3-beta*d;D=(1+beta*s/3)**3-beta**3;v=L-M
 assert beta>0 and 0<d<e and 0<ell<1<s/3<u<s
 assert M<3 and L<2*M and u*u<M*max(ell,(3-u)/2)
 assert k>0 and k*s/3>M and D*s/3>beta*beta
 for x in [ell,u]:
  y=(s-x)/2
  assert (1+beta*s/3)**3*x*y*y < (1+beta*x)*(1+beta*y)**2
 H=lambda t:2*v*t-(s-t)*(k*t-M)
 assert H(u)>0 and 2*k*u+2*v-k*s-M<0
 def obstruction(t):
  R=k*t-M;E=D*t-beta*beta
  B=v*t/R;J=(1+beta*s+beta*beta*t*(s-t))/E
  return (J-B*(s-t-B))*E*R*R
 cells=cert['cells'];prev=s/3;coefficients=[]
 for cell in cells:
  a=F(cell['lo']);z=F(cell['hi'])
  assert a==prev and a<z<=u
  values=[];matrix=[]
  for j in range(5):
   t=F(j,4)
   matrix.append([F(comb(4,i))*t**i*(1-t)**(4-i) for i in range(5)])
   values.append(obstruction(a+(z-a)*t))
  bern=solve(matrix,values)
  assert all(x>0 for x in bern)
  assert list(map(F,cell['bernstein']))==bern
  # A fifth-degree forward difference must vanish, consistent with quartic formula.
  direct=[obstruction(a+(z-a)*F(j,5)) for j in range(6)]
  assert sum((-1)**j*comb(5,j)*direct[j] for j in range(6))==0
  coefficients.extend(bern);prev=z
 assert prev==u
 return {'status':'PASS','cell_count':len(cells),'positive_coefficients':len(coefficients),'minimum_bernstein':str(min(coefficients))}

if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('certificate',type=Path);p.add_argument('--output',type=Path)
 a=p.parse_args();result=check(json.loads(a.certificate.read_text()))
 if a.output:a.output.write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(result,indent=2))
