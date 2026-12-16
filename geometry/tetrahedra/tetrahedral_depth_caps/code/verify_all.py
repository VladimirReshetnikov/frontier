#!/usr/bin/env python3
"""Reproduce every new acceptance test using exact rational arithmetic.

This checker does not rerun the inherited 125-case finite contact forest.
Its source and complete records are delivered separately under inherited/.
Run with assertions enabled: python3 code/verify_all.py
"""
from fractions import Fraction as F
from pathlib import Path
from decimal import Decimal, localcontext
from math import isqrt
import json
import mean_variance as mv
import diagonal_certificate as dc
import envelope_certificate as ec

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'verification'
checks = []

def check(name, margin, strict=True):
    margin = F(margin)
    ok = margin > 0 if strict else margin >= 0
    checks.append({'name': name, 'margin': str(margin), 'strict': strict,
                   'passed': ok})
    assert ok, (name, str(margin))

def save(name, value):
    (OUT / name).write_text(json.dumps(value, indent=2) + '\n')

def floor_cuberoot(n):
    assert n >= 0
    lo, hi = 0, 1
    while hi**3 <= n:
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**3 <= n:
            lo = mid
        else:
            hi = mid
    assert lo**3 <= n < (lo+1)**3
    return lo

def cube_bracket(x, scale=10**24):
    x = F(x)
    n = floor_cuberoot(x.numerator*scale**3//x.denominator)
    lo, hi = F(n, scale), F(n+1, scale)
    assert lo**3 <= x < hi**3
    return lo, hi

def decimal(x):
    x = F(x)
    return Decimal(x.numerator)/Decimal(x.denominator)

beta, E = F(5,2), F(7,100)
ell, u, W0 = F(629373,10**6), F(1496491,10**6), F(571801,10**5)
e, d, A, b = F(1369,20000), F(626243,10**7), F(81753,10**5), F(53,50)
cut, M = F(1393,1250), F(277,125)
dL, dS = F(124129,2000000), F(15097,250000)
ML, MS = F(2643,1250), F(8641,5000)
z = F(1,250)
theta0, D0, R0 = F(327,200), F(8461,4096), F(35343,10000)
Gamma = 2+e
kappa = D0/Gamma
theta = F(2,3)+(theta0-F(2,3))/kappa
assert theta == F(216324158,132203125)
q = e-d
zeta = min(4*(d-dL), d-dS)
assert zeta == F(22363,10**7)

check('strict_improvement_over_best_attachment', theta-F(81809,50000))
check('positive_row_excess', q)
check('depth_excess_below_global_range', E-e)
check('shifted_coordinates_positive', ell-d)
check('upper_coordinate_beyond_mean', u-(1+E/3))
check('lower_coordinate_below_mean', 1-ell)

def coordinate_ratio(p):
    v = (3+E-p)/2
    return (1+beta*(1+E/3))**3*p*v*v/((1+beta*p)*(1+beta*v)**2)

check('global_lower_coordinate_barrier', 1-coordinate_ratio(ell))
check('global_upper_coordinate_barrier', 1-coordinate_ratio(u))
check('global_centered_cap_below_half', F(1,2)-(u-1))
check('global_variance_start', W0-mv.wc(beta,1+E/3,u-1))
mean_result = mv.verify(beta,E,F(1,2))
save('mean_variance_certificate.json', mean_result)

check('global_actual_contact_cap', M*M-3*theta)
check('cut_beyond_endpoint_excursion', cut-(theta-1))
assert ML == 1+cut
check('special_actual_contact_cap', MS-(2+e-cut+theta/(1+cut)))
input_duals = json.loads((OUT/'diagonal_parameters.json').read_text())
diagonals = {}
for key, cap, diagonal in [('general',M,d),('low',ML,dL),('special',MS,dS)]:
    data = input_duals['diagonals'][key]
    assert F(data['e']) == e and F(data['d']) == diagonal and F(data['M']) == cap
    result = dc.certify(e,diagonal,cap,*[data[k] for k in ['x','y','mu']])
    assert result == data
    diagonals[key] = result
check('forced_positive_total_deficit',zeta)
check('deficit_below_amplification_split',z-zeta)
check('amplification_split_below_diagonal',d-z)
save('diagonal_certificate.json',{'theta':str(theta),'diagonals':diagonals,
                                 'zeta':str(zeta),'status':'PASS'})

params = {k:str(v) for k,v in [('beta',beta),('E',E),('W0',W0),('e',e),
                              ('d',d),('A',A),('b',b)]}
assert params == json.loads((OUT/'envelope_parameters.json').read_text())
envelope = ec.verify(params,str(OUT/'envelope_certificate.json'))

wz, local_bootstrap = mv.local_variance(beta,W0,q+z)
H = mv.sqrt_ceil(F(2,3)*wz*(q+z))
uz = 1+(q+z)/3+H
h, hz = u-d, uz-d
check('local_coordinate_below_global',u-uz)
check('positive_local_gap_cap',hz)
check('positive_row_product',A-b*d)
check('global_multiplicative_monotonicity',3*A-b*(h+4*d))
check('local_multiplicative_monotonicity',3*A-b*(hz+4*z))

def product_bound(gap_cap,total_deficit):
    return A**3*(A-b*total_deficit)*(1+total_deficit/gap_cap)**3

Qg, Ql = product_bound(h,z), product_bound(hz,zeta)
check('large_deficit_corner',16*Qg-theta**4)
check('small_deficit_corner',16*Ql-theta**4)

# Outward ceilings derived by integer comparisons, without floating point.
Rlo,R = cube_bracket(27*theta,10**6)
sqrt16 = mv.sqrt_ceil(16*theta,10**6)
G = sqrt16-3
check('volume_ceiling',R**3-27*theta)
check('reflected_budget_ceiling',(G+3)**2-16*theta,False)
check('ordered_mixed_volume_ceilings',R-G)
check('strict_depth_contraction',Gamma-D0)
check('paired_excursion_transfer',theta0-(F(2,3)+kappa*(theta-F(2,3))),False)
assert theta0 == F(2,3)+kappa*(theta-F(2,3))
check('row_cap_transfer',theta0-theta*(1+2*kappa)/3)
check('corner_transfer',27*theta0-(kappa*R+(1-kappa)*G)**3)
check('defect_transfer',(R0-1-D0)-(kappa**2*(R-1)+D0*(1-2*kappa)))

newlo,newhi = cube_bracket(729/theta)
oldlo,oldhi = cube_bracket(729/F(81809,50000))
check('strict_endpoint_improvement',oldlo-newhi)
with localcontext() as ctx:
    ctx.prec = 70
    upper = (decimal(729/theta).ln()/3).exp()
    old = (decimal(729/F(81809,50000)).ln()/3).exp()
    presentation = {'upper':str(upper),'best_attachment_upper':str(old),
                    'decrease':str(old-upper),'new_interval_width':str(upper-Decimal('4.5')),
                    'relative_interval_reduction_percent':str(100*(old-upper)/(old-Decimal('4.5')))}

constants = {k:str(v) for k,v in [('theta',theta),('theta0',theta0),('D0',D0),
             ('R0',R0),('e',e),('d',d),('dL',dL),('dS',dS),('M',M),('ML',ML),
             ('MS',MS),('cut',cut),('A',A),('b',b),('z',z),('zeta',zeta),('q',q),
             ('u',u),('ell',ell),('W0',W0),('wz',wz),('H',H),('uz',uz),('h',h),
             ('hz',hz),('Gamma',Gamma),('kappa',kappa),('R',R),('G',G),('Qg',Qg),('Ql',Ql)]}
result = {'status':'PASS','proof_decisions':'integer and Fraction comparisons only',
          'constants':constants,'checks':checks,'mean_bernstein_count':10,
          'envelope_cell_count':len(envelope['cells']),
          'envelope_bernstein_count':sum(len(c['bernstein']) for c in envelope['cells']),
          'local_bootstrap':local_bootstrap,
          'endpoint_brackets':{'new':[str(newlo),str(newhi)],'old':[str(oldlo),str(oldhi)]},
          'presentation_only':presentation}
save('new_bound_certificate.json', result)
print(json.dumps({'status':'PASS','theta':str(theta),'cube':str(729/theta),
                  'R':str(R),'G':str(G),'kappa':str(kappa),'uz':str(uz),
                  'checks':len(checks),'envelope_cells':len(envelope['cells']),
                  'presentation_only':presentation},indent=2))
