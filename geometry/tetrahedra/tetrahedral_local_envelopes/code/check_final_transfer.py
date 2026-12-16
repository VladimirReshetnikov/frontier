#!/usr/bin/env python3
"""Independent exact audit of the final scalar transfer.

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
    theta = F(81809,50000)
    theta0 = F(327,200)
    D0 = F(8461,4096)
    R0 = F(35343,10000)
    Rhat0 = F(3705983,1048576)
    tau0 = Rhat0**3/27
    C0 = F(468627,1000000)

    beta = F(5,2)
    E = F(7,100)
    e = F(68193,1000000)
    d = F(312107,5000000)
    A = F(818091,1000000)
    b = F(28,25)
    ell = F(629373,1000000)
    u = F(1496491,1000000)
    M = F(277,125)
    q = e-d
    B = A-b*d
    c = B/(u-d)
    Gamma = 2+e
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
    assert tau0 == F(50899119362977097087,31128880624384868352)
    assert 0 < C0 < 1

    denmax = (1+beta*(1+E/3))**3-beta**3
    corner_budget = kappa*R+(1-kappa)*G
    defect_budget = kappa*kappa*(R-1)+D0*(1-2*kappa)
    margins = {
        "target_minus_strongest_input_threshold":theta-F(81753,50000),
        "actual_contact_coordinate_cap":M*M-3*theta,
        "depth_authorization_2A_minus_theta":2*A-theta,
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
    old_upper_cube = F(12150000,27251)
    assert upper_cube == F(36450000,81809)
    assert upper_cube < old_upper_cube
    assert F(7637751,1000000)**3 > upper_cube
    assert F(7637750,1000000)**3 < upper_cube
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
                      ell=ell,u=u,M=M,B=B,c=c,Gamma=Gamma,kappa=kappa,R=R,G=G,
                      corner_budget=corner_budget,defect_budget=defect_budget)
    return {
        "status":"PASS",
        "scope":"Exact scalar checks only; the diagonal, envelope, finite, and geometric arguments are separate premises.",
        "parameters":{key:str(value) for key,value in parameters.items()},
        "positive_margins":packed_margins,
        "upper_endpoint_cube":str(upper_cube),
        "outward_decimal_endpoint":"7.637751",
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
