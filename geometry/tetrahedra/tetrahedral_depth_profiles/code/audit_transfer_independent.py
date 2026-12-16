#!/usr/bin/env python3
"""Independent exact scalar reconstruction at the final depth-profile target.

No producer or supplied verification module is imported.  This checks the
scalar transfer, rounded finite thresholds, and a rational enclosure of the
final upper endpoint.  The depth theorem and finite theorem remain separate
mathematical dependencies.
"""
from fractions import Fraction as F
from pathlib import Path
import json

theta0 = F(41, 25)
D0 = F(529, 256)
Gamma = F(1293, 625)
theta = F(40694834, 24796875)
kappa = D0 / Gamma
R0 = F(35379, 10000)
R = F(442329, 125000)
G = F(106213, 50000)

assert theta == F(2, 3) + Gamma / D0 * (theta0-F(2, 3))
assert kappa == F(330625, 331008)
assert 0 < kappa < 1
assert (R-F(1, 10**6))**3 < 27*theta < R**3
assert (G+3-F(1, 10**6))**2 < 16*theta < (G+3)**2
assert (R0-F(1, 10**4))**3 < 27*theta0 < R0**3

strict = {
    'Gamma_gt_D0': Gamma-D0,
    'theta_gt_theta0': theta-theta0,
    'theta0_gt_one': theta0-1,
    'two_gt_theta': 2-theta,
    'R_cube': R**3-27*theta,
    'G_square': (G+3)**2-16*theta,
    'R_gt_G': R-G,
    'R_gt_1_plus_Gamma': R-1-Gamma,
    'row_cap': theta0-theta*(1+2*kappa)/3,
    'corner': 27*theta0-(kappa*R+(1-kappa)*G)**3,
    'defect': R0-1-D0-(kappa**2*(R-1)+D0*(1-2*kappa)),
    'pair_slope_positive': theta-F(2, 3),
}
assert all(x > 0 for x in strict.values())
pair = theta0-(F(2, 3)+kappa*(theta-F(2, 3)))
assert pair == 0

def ceil_at_scale(x, scale):
    return F(-(-x.numerator*scale//x.denominator), scale)

Rhat0 = ceil_at_scale(R0, 2**20)
C0 = ceil_at_scale(R0-1-D0, 10**6)
tau0 = Rhat0**3/27
assert Rhat0 == F(1854879, 524288)
assert C0 == F(235747, 500000)
assert tau0 == F(236364902385199757, 144115188075855872)
assert tau0 > theta0 and C0 > R0-1-D0

upper_cube = 729/theta
assert upper_cube == F(18076921875, 40694834)
lower = F(7630067850434815, 10**15)
upper = F(7630067850434816, 10**15)
assert lower**3 < upper_cube < upper**3
assert upper_cube < 729/F(82029, 50000)

record = {
    'status': 'PASS',
    'parameters': {k: str(v) for k, v in dict(theta0=theta0, D0=D0,
      Gamma=Gamma, theta=theta, kappa=kappa, R0=R0, R=R, G=G,
      Rhat0=Rhat0, C0=C0, tau0=tau0).items()},
    'strict_margins': {k: str(v) for k, v in strict.items()},
    'pair_margin': str(pair),
    'upper_endpoint_cube': str(upper_cube),
    'upper_endpoint_enclosure': [str(lower), str(upper)],
    'pair_strictness': 'The analytic theorem gives D_original>Gamma, so lambda=D0/D_original<kappa. The nonconstant clipped-pair expression is strictly increasing in lambda with positive slope theta-2/3. The constant clipped branch is 1<theta0. Thus the actual cap-cover inequality is strict even though its scalar endpoint margin is zero.',
    'defect_monotonicity': 'The geometric inequalities 1+D_original<=r<R imply lambda_actual*(R-1)>D0. The derivative of lambda^2*(R-1)+D0*(1-2*lambda) is therefore strictly positive on [lambda_actual,kappa]. Replacing r by R and then lambda_actual by kappa increases the defect budget strictly.',
    'scope': 'Independent fraction-only scalar arithmetic and strictness review. No analytic profile certificate or finite traversal is rerun here.'
}
out = Path(__file__).resolve().parents[1] / 'verification/transfer_independent.json'
out.write_text(json.dumps(record, indent=2)+'\n')
print(json.dumps(record, indent=2))
