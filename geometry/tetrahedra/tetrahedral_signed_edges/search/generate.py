#!/usr/bin/env python3
"""Optional numerical search for new proofs. Run in a separate output directory."""
import itertools,math
import json, lzma, shutil, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
R=426/100
c=54**(1/3)
U=10**6
up=math.ceil(math.log(R/c)*U)/U
bands={1:[330,500,680,900,1100,1450,1700,2050,2400,2700],2:[0,165,230,330],3:[0,76,108,126,145,165,230,330],4:[0,160,250,400,2700],5:[0,2700],6:[0,2700],7:[0,220,270,330,400,600,2700]}
ks=[0,1,1.5,2,2.25,2.5,2.75,3,3.5,4,4.5,5,6,7,8,9,10,11,12,15,19,24,32,45,64,96,144,220,350,600,1000,1800,3200]
def cap(S,k):
 A=R*S-1
 def deriv(q):
  return (k+1)*R*A-(k+2)*c*A*q+8*(2-k)*R*q**3+8*(k-1)*c*q**4
 q=brentq(deriv,1,R/c) if deriv(1)>0 else 1.
 return math.log(2*(R-c*q)/(R-(8*q**3+1)/S))+(k+1)*math.log(q)
def settings(p,n):
 l,r=bands[p][n:n+2]
 bmin=-4.0 if p!=4 else -1.1
 tab=[]
 for k in ([] if p in (5,6) else ks):
  pts=[math.ceil(max(bmin+k*up,cap(3+j/1000,k))*U)+1 for j in [l,r]]
  if tab and pts[0]==pts[1] and tab[-1][1]==tab[-1][2]:break
  tab.append([int(4*k),*pts])
 return [p,l,r,int(round(R*10**6)),int(round(up*U)),*((([92,-11,15,48,-1,0] if l<165 else [134,20,46,48,-1,0]) if p!=1 else ([110,14,14,27,27,0] if l<500 else [95,0,0,30,30,0])) if p<4 else [0]*6),tab]
I=range(4)
edges=list(itertools.permutations(I,2))
def rooted(t):
 d={j:i for i,j in t}
 if len(d)<3:return False
 for j in I:
  for _ in range(3):j=d.get(j,j)
  if j in d:return False
 return True
trees=[t for t in itertools.combinations(edges,3) if rooted(t)]
tri=[]
for h in I:
 i,j,k=[a for a in I if a!=h]
 tri.extend([[(i,j),(j,k),(k,i)],[(j,i),(k,j),(i,k)]])
def shift(case):
 return 0 if case[0] in (5,7) else int(case[1]>=(165 if case[0]<4 else 200) )

def build(case):
 p,l,r,R0,up0,*pars,tab=case
 R=R0/1e6
 unit=np.eye(16)
 x=dict(zip(edges,unit))
 s,T,B,Y=unit[12:]
 O=0*s
 W=[-sum(x[e] for e in t) for t in trees]
 C=[sum(x[e] for e in t) for t in tri]
 U0,U1=(C[0]+C[1])/2,(C[2]+C[3])/2
 z=[1,0,2,3] if p==2 else [1,0,3,2]
 chi=sum(d*(x[i,j]-x[z[i],z[j]]) for d,(i,j) in zip(pars,[(0,1),(0,2),(0,3),(2,0),(3,0),(2,3)]))/100
 a= B+chi-Y/4 if p<4 else 4*B-(U0+3*U1)/3 if p==4 else O
 u=x[0,2]-x[0,1];v=x[0,3]-x[0,1]; w=x[2,0]-x[1,0];t=x[2,0]-x[3,0];z=x[2,0]-x[0,1]
 pos=[w,O,t,z,a-u,a+v+t-u-w]
 neg=[u,v+t,a-w,a+t-w,a+z-u-w,a]
 center=(u+v+t)/2 if shift(case) else sum(neg)/6
 pos=[j-center for j in pos];neg=[j-center for j in neg]
 if p==5:
  pos=[w,O,t,z,O,-w,t-w,z-u-w];neg=[u,v+t,-u,v+t-u-w,O,O]
  # Group 5 uses unshifted lists.
 if p==7:
  pos=[O]*6;neg=[O]*6;center=O
 d=1 if p!=4 else 27/16
 P=[1,2,2,1,d,d];N=[1,1,d,2*d,d,2*d]
 if p==5:
  d=0.05
  P=[1,2,2,1,2*d,d,2*d,d]
  N=[1,1,d,d,0,0]
 if p==7:P=N=[0]*6
 # f<=0, list of exponentials, constant,linear, scaling
 rows=[(list(zip(pos,P)),0,O,.25), ([(a,1/64) for a in W],-1,O,4)]
 rows.extend([([(C[j],.5),(C[j+1],.5)],-R**3/54,O,1.) for j in range(0,8,2)])
 rows.append(([(a-.3*T,1/8) for a in C],-1,O,2))
 rows.extend([([(x[i,j],1.) for j in I if i!=j],-3,-s,1) for i in I])
 rows.extend([([],3,s,1) for i in I])
 rows.extend([([],-const,f,1.) for f,const in [(s,r/1000),(-s,-l/1000),(T,up0/1e5),(-T,0),(B,-.26),(-B,4 if p!=4 else 1.1)]])
 for K,L,H in tab:
  k=K/4
  slope=(H-L)/(1000*(r-l))
  rows.append(([],-L/1e6+slope*l/1000,B+k*T/10-slope*s,1/max(1,k/10,abs(slope))))
 if p<4:
  rows.append(([(C[i]+C[j]-1.5*Y,.25) for i in [0,1] for j in [2,3]],-1,O,1))
  rows.append(([],-.49,Y,1))
 else:
  rows.append(([],-.49,-Y,1))
  rows.append(([],-.49,Y,1))
 if p==7:
  rows[-2]=([(C[i]-3*Y,.5) for i in [2,3]],-1,O,1)
  # affine upper bound on log(2*exp(B)+.057) in the active range
  rows[0]=([], -0.72, Y-.94*B,1.)
 if p in [1,2,3]:rows.extend([([],-.72,-x[0,1],1.),([],-.72,-x[1,0],1.)])
 if p==4:rows.append(([],-.85,-x[0,1],1.))
 if p in (5,7):rows.append(([],.85,x[0,1],1.))
 if p==6:rows.append(([],.72,x[1,0],1.))
 return rows,list(zip(neg+list(unit[:12]),N+[1]*12))
def export(case,fn):
 rows,coords=build(case)
 with open(fn,'w') as f:
  print(len(rows),file=f)
  for es,a,b,scale in rows:
   print(len(es),a,*b,scale,file=f)
   for z,d in es:print(d,*z,file=f)
  for z,d in coords:print(d,*z,file=f)


def generate(name,path,build):
 p=int(name[0])
 case=settings(p,int(name[1:]))
 model=build/'model.txt'
 export(case,model)
 raw=build/'nodes.txt'
 packed=build/'small.txt'
 print("Searching",name,flush=True)
 with model.open() as inp, raw.open('w') as out:
  subprocess.run([build/'solve'],stdin=inp,stdout=out,check=True)
 with model.open() as inp, packed.open('w') as out:
  subprocess.run([build/'round',raw],stdin=inp,stdout=out,check=True)
 with lzma.open(path,'xt',preset=3) as out, packed.open() as inp:
  print(json.dumps([shift(case),case]),file=out)
  shutil.copyfileobj(inp,out)

if __name__=='__main__':
 names=[f'{letter}{i}' for letter,p in [(str(i),i) for i in bands] for i in range(len(bands[p])-1)]
 if len(sys.argv)<2 or any(n not in names for n in sys.argv[2:]):
  raise SystemExit("Usage: python3 generate.py NEW_DIR [10 11 ... 75]")
 dest=Path(sys.argv[1]).resolve()
 dest.mkdir(parents=True,exist_ok=False)
 here=Path(__file__).resolve().parent
 for f in ['audit.py','verify.py']:
  shutil.copy(here.parent/f,dest)
 proof=dest/'proof'
 proof.mkdir()
 with tempfile.TemporaryDirectory() as tmp:
  b=Path(tmp)
  for program in ['solve','round']:
   subprocess.run(['g++','-std=c++17','-O3','-march=native',here/(program+'.cpp'),'-o',b/program],check=True)
  for name in sys.argv[2:] or names:
   generate(name,proof/(name+'.xz'),b)
 print('Generated candidates only. Replay all bands with the exact checkers.')
