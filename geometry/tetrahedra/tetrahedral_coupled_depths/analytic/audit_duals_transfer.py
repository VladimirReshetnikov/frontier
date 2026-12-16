#!/usr/bin/env python3
"""Independent exact audit of the three reciprocal duals and transfer scalars.

This module imports no primary proof checker. It obtains the multipliers by
rational Gaussian elimination, evaluates the displayed dual formula directly,
checks a separate rational enclosure of the logarithm, authorizes the fixed
contact weights at both endpoints of the varying sum, and reconstructs all
transfer and outward-rounding comparisons.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse
import hashlib
import json

HERE=Path(__file__).resolve().parent


def solve_two(matrix, right):
    rows=[list(a)+[b] for a,b in zip(matrix,right)]
    for column in range(2):
        pivot=next(r for r in range(column,2) if rows[r][column])
        rows[column],rows[pivot]=rows[pivot],rows[column]
        scale=rows[column][column]
        rows[column]=[x/scale for x in rows[column]]
        for r in range(2):
            if r!=column:
                scale=rows[r][column]
                rows[r]=[x-scale*y for x,y in zip(rows[r],rows[column])]
    return [row[-1] for row in rows]


def multiply(values):
    result=F(1)
    for value in values:result*=value
    return result


def log_enclosure(value, terms=4):
    # log(value)=2*atanh(z); the geometric-series tail bound is valid
    # with either sign of z and uses no transcendental computation.
    assert value>0
    z=(value-1)/(value+1)
    assert abs(z)<1
    partial=2*sum((z**(2*j+1)/F(2*j+1) for j in range(terms)),F(0))
    error=2*abs(z)**(2*terms+1)/(F(2*terms+1)*(1-z*z))
    return partial-error,partial+error,error


def upward(value, denominator):
    n,r=divmod(value.numerator*denominator,value.denominator)
    return F(n+(r!=0),denominator)


def audit(parameters=None, certificate=None, output=None):
    if not __debug__:raise RuntimeError('Assertions must remain enabled; do not use python -O')
    parameters=Path(parameters) if parameters else HERE/'parameters.json'
    certificate=Path(certificate) if certificate else HERE/'duals_transfer_certificate.json'
    source=parameters.read_bytes();record=certificate.read_bytes()
    cfg=json.loads(source);primary=json.loads(record)
    assert primary['status']=='PASS'
    beta,e,E,theta,theta0,D0,a,ell,u=[F(cfg[k]) for k in
        ['beta','e','E','theta','theta0','D0','a','ell','u']]
    L=3+e;Gamma=L-1
    assert beta>0 and 0<e<=E and 1<theta0<theta<F(5,3)
    assert 0<ell<1<1+E/3<u<3 and a>theta-1>0
    assert Gamma>D0>2 and theta<4
    assert 3*(u-ell)**2<4
    barriers={}
    for name,t in [('lower',ell),('upper',u)]:
        other=(3+E-t)/2
        assert other>0
        numerator=(1+beta*(3+E)/3)**3*t*other*other
        denominator=(1+beta*t)*(1+beta*other)**2
        assert 0<numerator<denominator
        barriers[name]=1-numerator/denominator

    M=F(cfg['diagonals']['uniform']['M'])
    ML=F(cfg['diagonals']['low']['M'])
    MS=F(cfg['diagonals']['special']['M'])
    LS=a+1-theta
    assert M>0 and M*M>3*theta
    assert ML==1+a
    assert MS==Gamma/2+theta/(1+Gamma/2)
    assert LS>0
    # For 2<=D<=Gamma, D/2+theta/(1+D/2) increases since theta<4.
    assert theta<4 and Gamma/2>theta-1
    duals={}
    for name,cap,bottom in [('uniform',M,F(0)),('low',ML,F(0)),('special',MS,LS)]:
        data=cfg['diagonals'][name]
        weights=tuple(map(F,data['weights']));t=tuple(map(F,data['p0']))
        d=F(data['d'])
        assert 0<d<e and len(weights)==len(t)==3
        assert all(ell<point<u for point in t)
        assert t[0]>=t[1]>=t[2]>0
        assert weights==(cap,L-cap-bottom,bottom)
        assert all(w>=0 for w in weights) and sum(weights)==L
        endpoint_allocations=[]
        for actual_sum in (F(3),L):
            allocation=(cap,actual_sum-cap-bottom,bottom)
            assert sum(allocation)==actual_sum
            assert cap>=allocation[1]>=bottom>=0
            assert all(bottom<=w<=cap for w in allocation)
            assert tuple(x-y for x,y in zip(weights,allocation))==(F(0),L-actual_sum,F(0))
            endpoint_allocations.append(list(map(str,allocation)))
        # Since all these quantities are affine in actual_sum, checking
        # both endpoints establishes feasibility and the weight-difference
        # identity for every actual_sum in [3,L]. The reciprocal slack is
        # (L-actual_sum)/p_2 <= (L-actual_sum)/ell.
        rows=[[weights[j]/(t[j]*t[j]),F(1)/(t[j]*(1+beta*t[j]))] for j in (0,2)]
        mu,nu=solve_two(rows,[F(1),F(1)])
        assert 0<mu<ell and nu>0
        epsilon=tuple(1-mu*weights[j]/(t[j]*t[j])-nu/(t[j]*(1+beta*t[j])) for j in range(3))
        assert epsilon[0]==epsilon[2]==0
        correction=sum((min(v*(ell-point),v*(u-point)) for v,point in zip(epsilon,t)),F(0))
        ratio=multiply(1+beta*point for point in t)/(multiply(t)*(1+beta*(L-d)/3)**3)
        constant=(sum(t)+mu*sum((w/point for w,point in zip(weights,t)),F(0))
                  +correction-(L-d)-mu*(3-beta*d))
        margin=constant+nu*(ratio-1)/ratio
        assert ratio>0 and margin>0
        log_lo,log_hi,log_error=log_enclosure(ratio)
        log_margin=constant+nu*log_lo
        assert log_margin>0
        assert log_lo>=(ratio-1)/ratio
        # Monotonicity in the varying sum has positive lower bound
        # 1-mu/ell; the remaining logarithmic derivative is positive.
        assert 1-mu/ell>0 and 1+beta*mu>0
        got=primary['diagonal_certificates'][name]
        expected={'d':d,'mu':mu,'nu':nu,'correction':correction,'T':ratio,'C':constant,'margin':margin}
        for key,value in expected.items():assert F(got[key])==value,(name,key)
        assert tuple(map(F,got['stationarity_errors']))==epsilon
        # A simple common rational display bound for all three exact duals.
        assert margin>F(18,10**8)
        duals[name]={'status':'PASS','margin':str(margin),'margin_lower_bound':'9/50000000',
            'logarithm_lower_margin':str(log_margin),'logarithm_error_bound':str(log_error),
            'endpoint_allocations':endpoint_allocations,
            'positive_sum_derivative_lower_bound':str(1-mu/ell)}

    d,dL,dS=[F(cfg[k]) for k in ['d','dL','dS']]
    assert d==F(cfg['diagonals']['uniform']['d'])
    assert dL==F(cfg['diagonals']['low']['d'])
    assert dS==F(cfg['diagonals']['special']['d'])
    assert 0<dS<dL<d<e
    assert F(primary['deficits']['low_branch_each'])==d-dL
    assert F(primary['deficits']['high_branch_distinguished'])==d-dS
    geometry={
        'uniform_cap_square_margin':M*M-3*theta,
        'special_lower':LS,
        'special_middle_above_lower':3-MS-2*LS,
        'special_middle_below_upper':2*MS+LS-L,
        'coordinate_low_barrier_margin':barriers['lower'],
        'coordinate_high_barrier_margin':barriers['upper'],
    }
    for name,value in geometry.items():
        assert value>0 and F(primary['geometry'][name])==value

    # Reconstruct rounding from the finite constants rather than merely
    # check that the named values are some outward enclosures.
    R0,Rhat,tau,C0=[F(cfg['finite_thresholds'][k]) for k in ['R0','Rhat','tau0','C0']]
    assert (R0*10**4).denominator==1
    assert (R0-F(1,10**4))**3<27*theta0<=R0**3
    assert Rhat==upward(R0,2**20)
    assert tau==Rhat**3/27>theta0
    assert C0==upward(R0-1-D0,10**6)>R0-1-D0
    R,G=[F(cfg['transfer'][k]) for k in ['R','G']]
    kappa=D0/Gamma
    assert 0<kappa<1 and R>G>0
    assert (R-1)>Gamma
    # Identity at the paired-budget endpoint. Actual contraction lambda
    # is STRICTLY less than kappa, because the depth theorem is strict.
    assert kappa*(theta-F(2,3))==theta0-F(2,3)
    assert theta-F(2,3)>0
    critical_lambda=D0/(R-1)
    assert 0<critical_lambda<kappa
    f_at_kappa=kappa*kappa*(R-1)+D0*(1-2*kappa)
    f_at_critical=critical_lambda*critical_lambda*(R-1)+D0*(1-2*critical_lambda)
    assert f_at_kappa-f_at_critical==(kappa-critical_lambda)**2*(R-1)>0
    transfer={
        'R_cube_margin':R**3-27*theta,
        'G_square_margin':(G+3)**2-16*theta,
        'R_minus_G':R-G,
        'depth_margin':Gamma-D0,
        'pair_margin':theta0-F(2,3)-kappa*(theta-F(2,3)),
        'row_margin':theta0-theta*(1+2*kappa)/3,
        'corner_margin':27*theta0-(G+kappa*(R-G))**3,
        'defect_margin':R0-1-D0-f_at_kappa,
        'finite_corner_margin':tau-theta0,
        'finite_defect_margin':C0-(R0-1-D0),
    }
    for name,value in transfer.items():
        assert value==F(primary['transfer'][name]),name
        assert (value==0 if name=='pair_margin' else value>0),name
    assert F(primary['Gamma'])==Gamma and F(primary['kappa'])==kappa
    assert F(primary['target'])==theta
    cube=F(729)/theta
    assert F(primary['upper_cube'])==cube==F(7231623046875,16257362402)
    low,high=F('7.633585326628'),F('7.633585326629')
    assert low**3<cube<high**3
    original_lo,original_hi=map(F,primary['upper_endpoint_enclosure'])
    assert original_lo<=low<high<=original_hi
    result={'status':'PASS',
        'scope':'Independent rational dual, contact geometry, and scalar-transfer audit; finite forest remains separate.',
        'primary_modules_imported':[],
        'coordinate_barriers':{k:str(v) for k,v in barriers.items()},
        'diagonal_certificates':duals,
        'transfer':{k:str(v) for k,v in transfer.items()},
        'paired_transfer_is_endpoint_equality':True,
        'strictness_reason':'The depth theorem gives D_original>Gamma, hence lambda=D0/D_original<kappa. The paired budget has positive slope theta-2/3.',
        'defect_comparison_critical_lambda':str(critical_lambda),
        'defect_comparison_kappa_margin':str(kappa-critical_lambda),
        'target':str(theta),'upper_cube':str(cube),
        'upper_endpoint_enclosure':[str(low),str(high)],
        'parameters_sha256':hashlib.sha256(source).hexdigest(),
        'primary_certificate_sha256':hashlib.sha256(record).hexdigest()}
    out=Path(output) if output else HERE/'duals_transfer_independent_audit.json'
    out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'status':result['status'],'dual_count':len(duals),
        'all_dual_margins_exceed':'9/50000000','pair_margin':'0',
        'upper_endpoint_enclosure':result['upper_endpoint_enclosure'],
        'output':out.name},indent=2))
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--parameters',type=Path,default=HERE/'parameters.json')
    parser.add_argument('--certificate',type=Path,default=HERE/'duals_transfer_certificate.json')
    parser.add_argument('--output',type=Path,default=HERE/'duals_transfer_independent_audit.json')
    args=parser.parse_args();audit(args.parameters,args.certificate,args.output)
