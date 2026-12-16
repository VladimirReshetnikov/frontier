#!/usr/bin/env python3
"""Independent integer/fraction reconstruction of the new scalar transfer."""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from pathlib import Path
import json, argparse
assert __debug__
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--case',choices=['main','secondary'],default='main')
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
e=F(3429,50000) if args.case=='main' else F(69,1000)
theta0=F(821,500) if args.case=='main' else F(41,25)
Gamm=2+e;D0=F(529,256)
theta=F(2,3)+(theta0-F(2,3))*Gamm/D0;kappa=D0/Gamm

def outward_root(x,n,s):
    x=x*s**n
    lo=0;hi=1
    while F(hi**n)<x:hi*=2
    while lo+1<hi:
        m=(lo+hi)//2
        if F(m**n)>=x:hi=m
        else:lo=m
    assert F((hi-1)**n)<x<=F(hi**n)
    return F(hi,s)
R0=outward_root(27*theta0,3,10000)
R=outward_root(27*theta,3,10**12)
G=outward_root(16*theta,2,10**12)-3
assert theta==(F(1018547758,619921875) if args.case=='main' else F(8139434,4959375))
assert R0==(F(35393,10000) if args.case=='main' else F(35379,10000))
assert 1<theta0<theta<2 and F(0)<kappa<F(1)
mar={
'gamma':Gamm-D0,
'finite_radius':R0**3-27*theta0,
'root_R':R**3-27*theta,
'root_G':(G+3)**2-16*theta,
'order':R-G,
'pair':theta0-(F(2,3)+kappa*(theta-F(2,3))),
'row':theta0-theta*(1+2*kappa)/3,
'corner':27*theta0-(kappa*R+(1-kappa)*G)**3,
'defect':R0-1-D0-(kappa*kappa*(R-1)+D0*(1-2*kappa))}
assert mar['pair']==0
assert all(v>0 for k,v in mar.items() if k!='pair')
cube=F(729)/theta
old=F(729)/F(13565334,8265625)
assert cube<old
out={'status':'PASS','theta':str(theta),'Gamma':str(Gamm),'kappa':str(kappa),'R0':str(R0),'R':str(R),'G':str(G),'upper_cube':str(cube),'margins':{k:{'rational':str(v),'decimal':str(float(v))} for k,v in mar.items()}}
p=args.output;p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
