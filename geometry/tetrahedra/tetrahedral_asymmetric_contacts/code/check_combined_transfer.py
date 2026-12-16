#!/usr/bin/env python3
"""Exact audit of the new forced-row amplification and final scalar transfer.
Adapted from the scalar checker in the supplied local-envelope report.

All acceptance decisions use integers or fractions. Decimal evaluations are
display data only. The finite alternative, diagonal certificate, envelope
certificate, and geometric lemmas are separate mathematical premises.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from pathlib import Path
import argparse
import json


def ceil_root(target, degree, scale, lower, upper):
    """Least n/scale whose degree-th power is at least target."""
    assert F(lower, scale)**degree < target <= F(upper, scale)**degree
    while upper-lower > 1:
        mid = (lower+upper)//2
        if F(mid,scale)**degree >= target:
            upper = mid
        else:
            lower = mid
    result = F(upper,scale)
    assert result**degree >= target
    assert (result-F(1,scale))**degree < target
    return result


def audit():
    theta = F(81859,50000)
    theta0 = F(409,250)
    D0 = F(8461,4096)
    R0 = F(707,200)
    Rhat0 = F(3706717,1048576)
    tau0 = Rhat0**3/27
    C0 = F(469327,1000000)

    beta = F(5,2)
    E = F(7,100)
    e = F(6819,100000)
    d = F(31170461,500000000)
    dstar = F(59689623,1000000000)
    epsilon = d-dstar
    A = F(102283,125000)
    b = F(53,50)
    ell = F(629373,1000000)
    u = F(1496491,1000000)
    M = F(4432399,2000000)
    q = e-d
    B = A-b*d
    c = B/(u-d)
    forced_product = (A-b*epsilon)*(A+c*epsilon)**3
    Gamma = 2+e
    Mstar = Gamma/2+theta/(1+Gamma/2)
    floor_min = F(5,3)-theta
    floor_max = (5+e)/3-theta
    special_weights = [Mstar,3+e-Mstar-floor_max,floor_max]
    kappa = D0/Gamma

    # Outward rational ceilings, found and certified without floating point.
    # G+3 bounds 4*sqrt(theta), so the square-root comparison uses 16*theta.
    R = ceil_root(27*theta,3,10**6,3*10**6,4*10**6)
    G = ceil_root(16*theta,2,10**6,5*10**6,6*10**6)-3

    assert 0 < d < e < E
    assert theta0 < theta < 2
    assert 0 < kappa < 1
    assert u > ell > d
    assert b > 0 and A > 0 and B > 0 and c > 0
    assert (3+e)/2 < M < 3
    assert tau0 == F(50929368303846103813,31128880624384868352)
    assert 0 < dstar < d
    assert 0 < C0 < 1

    denmax = (1+beta*(1+E/3))**3-beta**3
    corner_budget = kappa*R+(1-kappa)*G
    defect_budget = kappa*kappa*(R-1)+D0*(1-2*kappa)
    margins = {
        "target_minus_strongest_input_threshold":theta-F(81809,50000),
        "actual_contact_coordinate_cap":M*M-3*theta,
        "forced_diagonal_gap":epsilon,
        "special_cap_monotonicity_4_minus_theta":4-theta,
        "special_cap_below_three":3-Mstar,
        "special_cap_above_endpoint_half_sum":Mstar-(3+e)/2,
        "special_lower_floor_positive":floor_min,
        "special_middle_above_floor_at_L3":3-Mstar-2*floor_min,
        "special_middle_below_cap_at_Lmax":2*Mstar-(3+e)+floor_max,
        "depth_authorization_fourth_power":16*forced_product-theta**4,
        "authorized_depth_minus_base":Gamma-D0,
        "positive_shifted_coordinate":ell-d,
        "positive_uniform_shifted_product":B,
        "crude_four_row_product_monotonicity":3*c*B-b*(A+3*c*d),
        "envelope_substitution_coefficient":beta*beta-d*denmax,
        "R_ceiling_cubed":R**3-27*theta,
        "G_ceiling_squared":(G+3)**2-16*theta,
        "R_minus_G":R-G,
        "depth_range_R_minus_one_minus_Gamma":R-1-Gamma,
        "effective_pair_transfer":theta0-(F(2,3)+kappa*(theta-F(2,3))),
        "row_cap_transfer":theta0-theta*(1+2*kappa)/3,
        "corner_transfer_weaker_threshold":27*theta0-corner_budget**3,
        "corner_transfer_actual_finite_threshold":Rhat0**3-corner_budget**3,
        "defect_transfer_weaker_threshold":R0-1-D0-defect_budget,
        "defect_transfer_actual_finite_threshold":C0-defect_budget,
        "finite_corner_outward_rounding":tau0-theta0,
        "finite_defect_outward_rounding":C0-(R0-1-D0),
    }
    for name, value in margins.items():
        assert value > 0, (name, value)

    # All endpoint conclusions are algebraic. Radicals enter display only.
    upper_cube = F(729,1)/theta
    old_upper_cube = F(36450000,81809)
    assert upper_cube == F(36450000,81859)
    assert upper_cube < old_upper_cube
    assert F(7636196,1000000)**3 > upper_cube
    assert F(7636195,1000000)**3 < upper_cube
    margins["endpoint_cube_improvement"] = old_upper_cube-upper_cube
    with localcontext() as context:
        context.prec = 70
        def dec(x): return Decimal(x.numerator)/Decimal(x.denominator)
        upper = dec(upper_cube)**(Decimal(1)/3)
        old_upper = dec(old_upper_cube)**(Decimal(1)/3)
        display = {
            "upper_endpoint":str(upper),
            "strongest_input_endpoint":str(old_upper),
            "absolute_endpoint_reduction":str(old_upper-upper),
            "old_interval_width":str(old_upper-Decimal('4.5')),
            "new_interval_width":str(upper-Decimal('4.5')),
            "percent_interval_width_reduction":str(100*(old_upper-upper)/(old_upper-Decimal('4.5'))),
        }
        packed_margins = {name:{"exact":str(value),"display":str(dec(value))}
                          for name,value in margins.items()}
    parameters = dict(theta=theta,theta0=theta0,D0=D0,R0=R0,Rhat0=Rhat0,
                      tau0=tau0,C0=C0,beta=beta,E=E,e=e,d=d,q=q,A=A,b=b,
                      ell=ell,u=u,M=M,B=B,c=c,dstar=dstar,epsilon=epsilon,
                      forced_product=forced_product,Gamma=Gamma,Mstar=Mstar,
                      floor_min=floor_min,floor_max=floor_max,kappa=kappa,R=R,G=G,
                      corner_budget=corner_budget,defect_budget=defect_budget)
    return {
        "status":"PASS",
        "scope":"Exact scalar checks only; the diagonal, envelope, finite, and geometric arguments are separate premises.",
        "parameters":{key:str(value) for key,value in parameters.items()},
        "positive_margins":packed_margins,
        "upper_endpoint_cube":str(upper_cube),
        "outward_decimal_endpoint":"7.636196",
        "display":display,
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args = parser.parse_args()
    result = audit()
    text = json.dumps(result,indent=2)+'\n'
    if args.output: args.output.write_text(text)
    print(text,end='')
