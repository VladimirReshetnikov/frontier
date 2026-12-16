#!/usr/bin/env python3
"""Exact schedule certificate, conditional on the separately checked backends.

The only non-elementary numerical input is beta_16^2 <= 2689/10000.
It is supplied by the parent's finite support certificate, not proved here.
The other backend bounds are explicitly listed below.  The certificate
charges every local route and the infinite recursive terminal route.
"""
from fractions import Fraction as F
from pathlib import Path
import json
from verify_polynomial_space import (add, sub, mul, div, rat, sqrt_interval,
                                    KAPPA, record, dec)

Q = F(63,100)
RS = [16,10,7,6,5]
ETA = [F(1,9),F(8869,450000),F(407,20000),F(109,10000),F(3,200)]
TAIL = F(2293,100000)
DELTA = F(1,12)
LOG_UPPER = {16:F(4),10:F(1661,500),7:F(14037,5000),6:F(517,200),5:F(1161,500),4:F(2)}
EPS = F(1,100000)


def alpha(r):
    return sqrt_interval(rat(F(2*(r-1),r*r)))


def beta(r):
    if r==16:
        return sqrt_interval(rat(F(2689,10000)))
    if r==10:
        return rat(F(27,50))
    squares = {7:F(24,49),6:F(4,9),5:F(12,25),4:F(1,2)}
    return mul(rat(1+EPS),sqrt_interval(rat(squares[r])))


def main():
    gate_rows = []
    cumulative = F(0)
    for depth,(r,eta) in enumerate(zip(RS,ETA)):
        upper = LOG_UPPER[r]
        # Strict logarithmic upper bounds are checked without real arithmetic.
        if r not in (4,16):
            assert r**upper.denominator < 2**upper.numerator
        else:
            assert r == 2**upper.numerator and upper.denominator==1
        prev=cumulative
        cumulative+=eta
        if depth==0:
            qr = DELTA+upper*cumulative
            q2c = DELTA+2*upper*cumulative
        else:
            qr = max(DELTA,prev)+upper*cumulative
            q2c = prev+2*upper*cumulative
        lq2 = (1+2*upper)*cumulative
        assert qr<1 and q2c<1 and lq2<=1
        gate_rows.append({"depth":depth,"r":r,"eta":str(eta),
                          "cumulative":str(cumulative),"log2_upper":str(upper),
                          "QR":str(qr),"Q2C":str(q2c),"LQ2":str(lq2)})
    assert cumulative == F(17707,100000)
    assert cumulative+TAIL == F(1,5)
    assert Q>F(11,20)

    paid=rat(0)
    mu=F(1)
    route_rows=[]
    local_spaces=[]
    for depth,(r,eta) in enumerate(zip(RS,ETA)):
        k=div(mul(KAPPA,rat(mu)),sqrt_interval(rat(eta)))
        assert alpha(r)[1] < beta(r)[0]
        local=mul(beta(r),k)
        route=add(paid,local)
        assert route[1] < F(2493,250) # 9.972
        route_rows.append({"depth":depth,"r":r,"wire_mass":str(mu),
                           "paid_prefix":record(paid),"local_route":record(route),
                           "local_space":record(local)})
        local_spaces.append(local)
        paid=add(paid,mul(alpha(r),k))
        mu*=F(2,r)
    assert mu==F(1,1050)
    gamma=div(rat(F(1,2)),sqrt_interval(rat(Q)))
    first_tail_k=div(mul(KAPPA,rat(mu)),sqrt_interval(rat(TAIL*(1-Q))))
    tail_total=div(mul(alpha(4),first_tail_k),sub(rat(1),gamma))
    terminal=add(paid,tail_total)
    first_tail_local=add(paid,mul(beta(4),first_tail_k))
    assert terminal[1] < F(2493,250)
    # All tail local routes are bounded by the terminal route.
    assert beta(4)[1] < div(alpha(4),sub(rat(1),gamma))[0]
    assert alpha(4)[1] < beta(4)[0]
    # Root is strictly dominant in both time and stored-table space.
    root = route_rows[0]["local_route"]
    root_interval=(F(root["lower_rational"]),F(root["upper_rational"]))
    assert terminal[1]<root_interval[0]
    for row in route_rows[1:]:
        assert F(row["local_route"]["upper_rational"]) < root_interval[0]
    for x in local_spaces[1:]:
        assert x[1]<root_interval[0]
    assert mul(beta(4),first_tail_k)[1]<root_interval[0]
    assert mul(beta(4),first_tail_k)[1]<F(1,20)

    # The unconstrained optimal 5/tail split is supplied only descriptively.
    # Its proof comes from the exact Holder argument in the manuscript.
    result={"status":"all exact assertions passed",
            "scope":"Schedule certificate, conditional on the separately verified local backend bounds.",
            "beta16_square_required_upper":"2689/10000",
            "beta10_required_upper":"27/50",
            "small_backend_multiplicative_slack":str(1+EPS),
            "safe_time_and_space_coefficient":"2493/250",
            "prefix_alphabets":RS,"prefix_eta":[str(x) for x in ETA],
            "tail_mass":str(TAIL),"tail_ratio":str(Q),
            "packing_gates":gate_rows,"paid_local_routes":route_rows,
            "first_tail_local":record(first_tail_local),
            "terminal_route":record(terminal),
            "root_route":record(root_interval),
            "tail_local_dominance_verified":True,"root_dominance_verified":True}
    out=Path(__file__).resolve().parent.parent / "results/cached_schedule_certificate.json"
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({"status":result["status"],
                      "root_upper":dec(root_interval[1]),
                      "terminal_upper":dec(terminal[1]),
                      "other_local_route_upper":[row["local_route"]["upper_decimal"] for row in route_rows[1:]],
                      "output":str(out)},indent=2))


if __name__=="__main__":
    main()
