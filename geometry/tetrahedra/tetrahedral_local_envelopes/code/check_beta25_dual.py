"""Global tilted row estimates and local dual for the stronger candidate."""
from fractions import Fraction as F
from certify_dual import certify,wc,dec
import json
beta=F(5,2);E=F(7,100);M=F(277,125);m=1+E/3
ell=F(629373,10**6);u=F(1496491,10**6);W0=F(571801,100000)
e=F(68193,10**6);d=F(312107,5*10**6);theta=F(81809,50000)
x=F(11163911,10**7);y=F(4960497,5*10**6);mu=F(551923,5*10**6)
checks={}
def check(name,val):
 checks[name]=val
 assert val>0,(name,val)
def ratio(p):
 other=(3+E-p)/2
 return (1+beta*m)**3*p*other**2/((1+beta*p)*(1+beta*other)**2)
check('lower coordinate endpoint',1-ratio(ell));check('upper coordinate endpoint',1-ratio(u))
check('global variance',W0-wc(beta,m,u-1))
check('actual contact cap',M*M-3*theta)
r=certify(e,d,x,y,mu,quiet=True,beta=beta,W0=W0,M=M)
check('diagonal cap',r['margin'])
for key,val in checks.items():print(key,dec(val))
print('ALL PASSED')
def encode(o):
 if isinstance(o,F):return {'rational':str(o),'decimal':dec(o)}
 if isinstance(o,list):return [encode(x) for x in o]
 if isinstance(o,tuple):return [encode(x) for x in o]
 if isinstance(o,dict):return {k:encode(v) for k,v in o.items()}
 return o
import argparse
from pathlib import Path
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output',type=Path)
args=parser.parse_args()
result=encode({'params':{k:v for k,v in globals().copy().items() if isinstance(v,F)},'checks':checks,'dual':r})
if args.output: args.output.write_text(json.dumps(result,indent=2)+'\n')
