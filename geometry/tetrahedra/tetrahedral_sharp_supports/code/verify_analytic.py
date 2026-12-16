#!/usr/bin/env python3
"""Run all new exact analytic certificates with Python's standard library.

Usage:
  python3 code/verify_analytic.py --output verification/analytic_replay

The completed finite contact theorem is a separate premise. This command does
not repeat its 125-case traversal or establish that any finite run succeeded.
Do not use Python -O: assertions are mathematical acceptance checks.
"""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal,localcontext
from math import isqrt
import argparse,hashlib,json

from diagonal_certificate import certify as diagonal_certify
from diagonal_independent import check as diagonal_independent
from certify_sharp_envelope import certify_envelope,certify_pair,certify_vertices
from sharp_independent import audit as sharp_independent


def ceil_fraction(value,scale):
 n=-(-value.numerator*scale//value.denominator)
 result=F(n,scale)
 assert result>=value>result-F(1,scale)
 return result


def ceil_root(value,degree,scale,lo,hi):
 assert F(lo,scale)**degree<value<=F(hi,scale)**degree
 while hi-lo>1:
  mid=(lo+hi)//2
  if F(mid,scale)**degree>=value:hi=mid
  else:lo=mid
 result=F(hi,scale)
 assert result**degree>=value>(result-F(1,scale))**degree
 return result


def scalar_checks(cfg):
 p={k:F(v) for k,v in cfg['analytic'].items()}
 theta,beta,E,e,d,d0,A,b,C,k=[p[x] for x in ['theta','beta','E','e','d','d0','A','b','C','k']]
 base={k:F(v) for k,v in cfg['finite_base'].items()}
 theta0,D0=base['theta0'],base['D0']
 gd={k:F(v) for k,v in cfg['global_diagonal'].items()}
 sd={k:F(v) for k,v in cfg['special_diagonal'].items()}
 for q in [gd,sd]:
  assert q['beta']==beta and q['e']==e
 assert gd['d']==d and sd['d']==d0
 assert gd.get('theta',theta)==theta
 M=gd['M'];Ms=sd['M']
 assert 1<theta0<theta<2 and 0<=d0<d<e<=E
 assert beta>0 and b>=0 and k>=0
 Gamma=2+e;kappa=D0/Gamma
 assert 0<kappa<1
 R0=ceil_root(27*theta0,3,10**4,3*10**4,4*10**4)
 Rhat0=ceil_fraction(R0,2**20)
 tau0=Rhat0**3/27
 C0=ceil_fraction(R0-1-D0,10**6)
 if 'transfer' in cfg:
  R,G=(F(cfg['transfer'][x]) for x in ['R','G'])
 else:
  R=ceil_root(27*theta,3,10**6,3*10**6,4*10**6)
  G=ceil_root(16*theta,2,10**6,5*10**6,6*10**6)-3
 corner=kappa*R+(1-kappa)*G
 defect=kappa*kappa*(R-1)+D0*(1-2*kappa)
 special_bound=Gamma/2+theta/(1+Gamma/2)
 margins={
  'global_contact_coordinate_cap':M*M-3*theta,
  'special_contact_coordinate_cap':Ms-special_bound,
  'authorized_depth_exceeds_base':Gamma-D0,
  'special_diagonal_stronger':d-d0,
  'positive_shifted_coordinate':F(1,2)-d,
  'positive_row_lower_bound':A-b*d,
  'positive_pair_coefficient':C-k*d,
  'R_ceiling_cubed':R**3-27*theta,
  'G_ceiling_squared':(G+3)**2-16*theta,
  'R_exceeds_G':R-G,
  'depth_range':R-1-Gamma,
  'complementary_pair_transfer':theta0-(F(2,3)+kappa*(theta-F(2,3))),
  'row_cap_transfer':theta0-theta*(1+2*kappa)/3,
  'corner_transfer_weaker_threshold':27*theta0-corner**3,
  'corner_transfer_actual_threshold':Rhat0**3-corner**3,
  'defect_transfer_weaker_threshold':R0-1-D0-defect,
  'defect_transfer_actual_threshold':C0-defect,
  'base_corner_outward_rounding':tau0-theta0,
  'base_defect_outward_rounding':C0-(R0-1-D0),
 }
 for name,value in margins.items():assert value>0,(name,str(value))
 # These prove the monotonic bounds used in the special-row cap argument.
 # D_original>=2 and theta<2 place D_original/2 above theta-1.
 assert 1>theta-1 and 4>theta and Gamma>=2
 oldtheta=F(cfg['comparison']['strongest_input_theta'])
 assert theta>oldtheta
 uppercube=F(729)/theta;oldcube=F(729)/oldtheta
 assert uppercube<oldcube and F(9,2)**3<uppercube
 upperceil=ceil_root(uppercube,3,10**12,7*10**12,8*10**12)
 lowerfloor=upperceil-F(1,10**12)
 assert lowerfloor**3<uppercube<=upperceil**3
 margins['endpoint_cube_improvement']=oldcube-uppercube
 with localcontext() as ctx:
  ctx.prec=80
  dec=lambda x:Decimal(x.numerator)/Decimal(x.denominator)
  upper=dec(uppercube)**(Decimal(1)/3)
  old=dec(oldcube)**(Decimal(1)/3)
  display={
   'upper_endpoint':str(upper),
   'strongest_input_endpoint':str(old),
   'endpoint_reduction':str(old-upper),
   'percent_interval_width_reduction':str(100*(old-upper)/(old-Decimal('4.5'))),
   'rigorous_decimal_lower':str(dec(lowerfloor)),
   'rigorous_decimal_upper':str(dec(upperceil)),
  }
  packed={name:{'rational':str(value),'display':str(dec(value))} for name,value in margins.items()}
 return {'status':'PASS','scope':'Exact new scalar geometry and transfer checks; finite theorem remains separate.',
  'parameters':{name:str(value) for name,value in dict(theta=theta,theta0=theta0,D0=D0,R0=R0,Rhat0=Rhat0,tau0=tau0,C0=C0,Gamma=Gamma,kappa=kappa,R=R,G=G,M=M,Ms=Ms,special_bound=special_bound,corner_budget=corner,defect_budget=defect).items()},
  'positive_margins':packed,'upper_endpoint_cube':str(uppercube),'display':display}


def run(config,output):
 if not __debug__:raise RuntimeError('Assertions must be enabled; do not run with Python -O.')
 output=Path(output);output.mkdir(parents=True,exist_ok=True)
 cfg=json.loads(Path(config).read_text())
 p=cfg['analytic']
 results={}
 for tag in ['global','special']:
  cert=diagonal_certify(**cfg[tag+'_diagonal'])
  results[tag+'_diagonal_certificate']=cert
  results[tag+'_diagonal_independent']=diagonal_independent(cert)
 sharp={'envelope':certify_envelope(*[p[x] for x in ['beta','E','e','d','A','b']]),
        'pair':certify_pair(*[p[x] for x in ['beta','e','d','A','b','C','k']]),
        'vertices':certify_vertices(*[p[x] for x in ['theta','A','b','C','k','d','d0']])}
 results['sharp_certificate']=sharp
 results['sharp_independent']=sharp_independent(sharp)
 results['scalar_transfer']=scalar_checks(cfg)
 results['parameters_used']=cfg
 receipts={}
 for name,value in results.items():
  path=output/(name+'.json');data=(json.dumps(value,indent=2)+'\n').encode()
  path.write_bytes(data);receipts[path.name]=hashlib.sha256(data).hexdigest()
 here=Path(__file__).resolve().parent
 code_names=['verify_analytic.py','diagonal_certificate.py','diagonal_independent.py','certify_sharp_envelope.py','sharp_independent.py']
 summary={'status':'PASS',
  'scope':'All new exact analytic certificates. The complete 125-case finite contact theorem is a separate dependency.',
  'theta':p['theta'],'base_theta0':cfg['finite_base']['theta0'],
  'counts':{
   'global_diagonal_intervals':results['global_diagonal_certificate']['cell_count'],
   'special_diagonal_intervals':results['special_diagonal_certificate']['cell_count'],
   'envelope_intervals':sum(x['leaf_count'] for x in sharp['envelope']['pieces']),
   'pair_intervals':sharp['pair']['leaf_count'],'vertices':len(sharp['vertices']['vertices'])},
  'display':results['scalar_transfer']['display'],
  'output_sha256':receipts,
  'code_sha256':{name:hashlib.sha256((here/name).read_bytes()).hexdigest() for name in code_names},
  'configuration_sha256':hashlib.sha256(Path(config).read_bytes()).hexdigest()}
 (output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
 return summary

if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--output',type=Path,required=True)
 parser.add_argument('--params',type=Path,default=Path(__file__).resolve().with_name('parameters.json'))
 args=parser.parse_args();summary=run(args.params,args.output)
 print(json.dumps({k:v for k,v in summary.items() if k not in ['output_sha256','code_sha256']},indent=2))
