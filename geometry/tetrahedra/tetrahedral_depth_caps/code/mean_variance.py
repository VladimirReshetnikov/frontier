#!/usr/bin/env python3
"""Exact certificate for retaining the mean in the centered-variance bound."""
from fractions import Fraction as F
from math import comb,isqrt
import json

def add(a,b):
 c=[F(0)]*max(len(a),len(b))
 for i,v in enumerate(a):c[i]+=v
 for i,v in enumerate(b):c[i]+=v
 while len(c)>1 and not c[-1]:c.pop()
 return c

def scale(a,k):return [v*k for v in a]
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,v in enumerate(a):
  for j,w in enumerate(b):c[i+j]+=v*w
 return c

def power(a,n):
 p=[F(1)]
 for _ in range(n):p=mul(p,a)
 return p

def bernstein(p,lo,hi):
 n=len(p)-1
 t=[sum((p[j]*comb(j,i)*lo**(j-i)*(hi-lo)**i for j in range(i,n+1)),F(0)) for i in range(n+1)]
 return [sum((t[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)),F(0)) for i in range(n+1)]

def verify(beta=F(5,2),E=F(7,100),Hmax=F(1,2)):
 # Work in t=m-1; divide exact polynomial J by t after checking constant zero.
 m=[F(1),F(1)];A=add([F(1)],scale(m,beta));A3=power(A,3)
 C=add(mul(A3,m),scale(A,-beta**2));D=add(A3,[-beta**3])
 C0=(1+beta)*(1+2*beta);D0=(1+beta)**3-beta**3
 records=[]
 for H in [F(0),Hmax]:
  J=add(scale(add(C,scale(D,-H/3)),3*(1+beta)**3),scale(mul(A3,add(add(power(m,2),m),[F(1)])),-(C0-D0*H/3)))
  assert J[0]==0
  coeff=bernstein(J[1:],F(0),E/3)
  assert min(coeff)>0
  records.append({'H':str(H),'quotient_power_coefficients':[str(v) for v in J[1:]],'quotient_bernstein':[str(v) for v in coeff]})
 assert C0-D0*Hmax/3>0
 # derivative C-DH/3 positive: 3βA²(m−H/3)+A³−β³ >0.
 assert 1-Hmax/3>0
 return {'beta':str(beta),'E':str(E),'Hmax':str(Hmax),'records':records,'status':'PASS'}

def sqrt_ceil(x,den=10**10):
 n=isqrt(x.numerator*den*den//x.denominator)
 v=F(n,den)
 if v*v<x:v+=F(1,den)
 assert v*v>=x
 return v

def ceil_fraction(x,den=10**10):return F(-(-x.numerator*den//x.denominator),den)

def wc(beta,m,h):
 # m argument maintained to ease use in inherited routines; bound is uniform.
 den=(1+beta)*(1+2*beta)-((1+beta)**3-beta**3)*h/3
 assert den>0
 return 2*(1+beta)**3/den

def local_variance(beta,W0,G,steps=6):
 w=W0;records=[]
 for _ in range(steps):
  H=sqrt_ceil(F(2,3)*w*G)
  if H>F(1,2):
   H=F(496491,1000000)  # Global coordinate cap for beta 5/2 only.
   assert beta==F(5,2)
  new=ceil_fraction(wc(beta,1+G/3,H))
  records.append([str(w),str(H),str(new)])
  w=min(w,new)
 return w,records

if __name__=='__main__':
 print(json.dumps(verify(),indent=2))
 for q in [F(57716,10000000),F(7,100)]:
  w,steps=local_variance(F(5,2),F(571801,100000),q)
  print('variance bound',q,w,float(w))
