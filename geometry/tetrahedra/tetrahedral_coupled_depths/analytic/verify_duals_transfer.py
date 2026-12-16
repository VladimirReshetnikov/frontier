#!/usr/bin/env python3
"""Standalone exact replay of geometry, three tilted duals and reflected transfer.

Only Python's standard library is used. Every acceptance condition compares
integers or fractions. Decimal displays are not acceptance tests. This verifies
the analytic scalar certificates; it does not execute the finite contact forest.
"""
from fractions import Fraction as Q
from pathlib import Path
import argparse
import json
from math import prod


def require(predicate, name):
    if not predicate:
        raise ArithmeticError('Certificate failed: ' + name)


def evaluate_ratio(beta, total, coordinate):
    other = (total-coordinate)/2
    return ((1+beta*total/3)**3*coordinate*other**2 /
            ((1+beta*coordinate)*(1+beta*other)**2))


def dual_from_data(beta, e, lower, upper, data):
    total = 3+e
    weights = [Q(s) for s in data['weights']]
    tangent = [Q(s) for s in data['p0']]
    diagonal = Q(data['d'])
    require(len(weights)==len(tangent)==3, 'triple lengths')
    require(all(v>0 for v in tangent), 'positive tangent points')
    require(all(v>=0 for v in weights), 'nonnegative contact weights')
    require(sum(weights)==total, 'contact weight sum')
    require(0<diagonal<e, 'diagonal range')
    # Solve the two endpoint stationarity equations over Q.
    coefficients = [(w/(t*t), 1/(t*(1+beta*t)))
                    for w,t in zip(weights,tangent)]
    a,b = coefficients[0]
    c,d = coefficients[2]
    determinant = a*d-b*c
    require(determinant>0, 'positive dual determinant')
    mu = (d-b)/determinant
    nu = (a-c)/determinant
    require(0<mu<lower, '0 < mu < coordinate lower bound')
    require(nu>0, 'positive logarithmic multiplier')
    errors = [1-mu*a-nu*b for a,b in coefficients]
    correction = sum(error*((lower if error>=0 else upper)-point)
                     for error,point in zip(errors,tangent))
    transformed_ratio = (prod((1+beta*t)/t for t in tangent) /
                         (1+beta*(total-diagonal)/3)**3)
    constant = (sum(tangent)+mu*sum(w/t for w,t in zip(weights,tangent))
                +correction-(total-diagonal)-mu*(3-beta*diagonal))
    margin = constant+nu*(1-1/transformed_ratio)
    require(transformed_ratio>0, 'positive logarithm argument')
    require(margin>0, 'strict rational dual contradiction')
    return {'d':str(diagonal), 'mu':str(mu), 'nu':str(nu),
            'stationarity_errors':[str(x) for x in errors],
            'correction':str(correction), 'T':str(transformed_ratio),
            'C':str(constant), 'margin':str(margin),
            'margin_decimal':float(margin)}


def verify(parameters):
    p=parameters
    beta,e,E,theta,theta0,D0,a,lower,upper = [
        Q(p[k]) for k in ['beta','e','E','theta','theta0','D0','a','ell','u']]
    total=3+e
    require(beta>0 and 0<e<=E, 'tilt and excess ranges')
    require(1<theta0<theta<Q(5,3), 'target range')
    require(0<lower<1 and 1+E/3<upper<3, 'coordinate barrier ordering')
    require(evaluate_ratio(beta,3+E,lower)<1, 'global lower coordinate barrier')
    require(evaluate_ratio(beta,3+E,upper)<1, 'global upper coordinate barrier')
    require(3*(upper-lower)**2<4, 'variance below one')
    data=p['diagonals']
    Mg=Q(data['uniform']['M'])
    Ml=Q(data['low']['M'])
    Ms=Q(data['special']['M'])
    special_lower=a+1-theta
    require(Mg*Mg>3*theta, 'uniform actual-contact cap')
    require(Ml==1+a, 'low-maximum-depth contact cap')
    require(Ms==(2+e)/2+theta/(1+(2+e)/2), 'maximal-depth contact upper cap')
    require(special_lower>0, 'high-depth contact positive lower cap')
    geometry={
      'uniform_cap_square_margin':Mg*Mg-3*theta,
      'special_lower':special_lower,
      'special_middle_above_lower':3-Ms-2*special_lower,
      'special_middle_below_upper':2*Ms+special_lower-total,
      'coordinate_low_barrier_margin':1-evaluate_ratio(beta,3+E,lower),
      'coordinate_high_barrier_margin':1-evaluate_ratio(beta,3+E,upper),
    }
    for name,value in geometry.items():
        require(value>0, name)
    expected={
      'uniform':[Mg,total-Mg,Q(0)],
      'low':[Ml,total-Ml,Q(0)],
      'special':[Ms,total-Ms-special_lower,special_lower],
    }
    duals={}
    for name,cap in [('uniform',Mg),('low',Ml),('special',Ms)]:
        require(total/2<cap<3, name+' actual-contact cap range')
        require([Q(s) for s in data[name]['weights']]==expected[name],
                name+' contact weights authorized by geometry')
        duals[name]=dual_from_data(beta,e,lower,upper,data[name])
    d,dL,dS = [Q(p[k]) for k in ['d','dL','dS']]
    require(d==Q(data['uniform']['d']) and dL==Q(data['low']['d'])
            and dS==Q(data['special']['d']), 'diagonal aliases')
    require(0<dS<dL<d<e, 'ordered positive diagonal caps')
    deficits={'low_branch_each':d-dL,'high_branch_distinguished':d-dS}
    for name,value in deficits.items():
        require(value>0, name)
    Gamma=2+e
    kappa=D0/Gamma
    require(Gamma>D0>2, 'depth authorization larger than finite depth')
    require(theta==Q(2,3)+(theta0-Q(2,3))*Gamma/D0,
            'exact paired-budget endpoint')
    R,G = [Q(p['transfer'][k]) for k in ['R','G']]
    R0,Rhat,tau0,C0=[Q(p['finite_thresholds'][k])
                       for k in ['R0','Rhat','tau0','C0']]
    require(R0**3>=27*theta0, 'finite R0 outward cube bound')
    require(Rhat>=R0 and Rhat-R0<Q(1,2**20), 'finite dyadic outward rounding')
    require(tau0==Rhat**3/27 and tau0>theta0, 'finite corner threshold')
    require(C0>R0-1-D0, 'finite defect outward threshold')
    transfer={
      'R_cube_margin':R**3-27*theta,
      'G_square_margin':(G+3)**2-16*theta,
      'R_minus_G':R-G,
      'depth_margin':Gamma-D0,
      'pair_margin':theta0-(Q(2,3)+kappa*(theta-Q(2,3))),
      'row_margin':theta0-theta*(1+2*kappa)/3,
      'corner_margin':27*theta0-(kappa*R+(1-kappa)*G)**3,
      'defect_margin':R0-1-D0-(kappa**2*(R-1)+D0*(1-2*kappa)),
      'finite_corner_margin':tau0-theta0,
      'finite_defect_margin':C0-(R0-1-D0),
    }
    require(G+3>0, 'positive square root comparison')
    for name,value in transfer.items():
        require(value>=0 if name=='pair_margin' else value>0, name)
    require(transfer['pair_margin']==0, 'paired margin is exactly zero')
    # Native target and rigorous outward decimal enclosure.
    upper_cube=Q(729)/theta
    lo=Q('7.633585326628');hi=Q('7.633585326630')
    require(lo**3<upper_cube<hi**3, 'upper endpoint decimal enclosure')
    return {'status':'PASS','proof_scope':'analytic scalar certificates; finite forest separate',
            'geometry':{k:str(v) for k,v in geometry.items()},
            'diagonal_certificates':duals,
            'deficits':{k:str(v) for k,v in deficits.items()},
            'Gamma':str(Gamma),'kappa':str(kappa),
            'transfer':{k:str(v) for k,v in transfer.items()},
            'transfer_decimals':{k:float(v) for k,v in transfer.items()},
            'target':str(theta),'upper_cube':str(upper_cube),
            'upper_endpoint_enclosure':[str(lo),str(hi)]}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parameters',nargs='?',type=Path,
                        default=Path(__file__).with_name('parameters.json'))
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    result=verify(json.loads(args.parameters.read_text()))
    if args.output:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'status':result['status'],'target':result['target'],
                     'diagonal_margins':{k:v['margin_decimal'] for k,v in
                                         result['diagonal_certificates'].items()},
                     'transfer_margins':result['transfer_decimals']},indent=2))


if __name__=='__main__':
    main()
