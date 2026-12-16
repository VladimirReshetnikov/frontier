#!/usr/bin/env python3
"""Independent rational audit of two-largest-depth contact certificates.

This file imports no primary verifier. It reconstructs every polynomial
from exact values at equally spaced rational nodes using forward
differences, converts the interpolant to Bernstein form, and checks its
sign over every closed cell. The formula degree bounds are 21 for the
variance obstruction and 8 for the pair obstruction. No floating-point
comparison is an acceptance test. Explicit checks remain active under
python -O.

The finite contact theorem is a separate premise. This program verifies
the analytic depth authorization, including all geometric cap parameters,
dual certificates, continuous polynomial domains, and amplification
vertices. It may use a primary certificate's subdivision endpoints, but
does not trust its coefficients or claimed margins.
"""

from fractions import Fraction as Q
from itertools import product
from math import comb, factorial
from pathlib import Path
import argparse
import hashlib
import json


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rational(value):
    require(not isinstance(value, float), "A proof input was a JSON float")
    return Q(value)


def normalize_json(value):
    if isinstance(value, Q):
        return str(value)
    if isinstance(value, dict):
        return {str(k): normalize_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [normalize_json(v) for v in value]
    return value


def multiply(values):
    result = Q(1)
    for value in values:
        result *= value
    return result


def ratio(beta, total, coordinate):
    remaining = (total - coordinate) / 2
    require(coordinate > 0 and remaining > 0, "Coordinate barrier domain")
    return ((1 + beta * total / 3) ** 3 * coordinate * remaining ** 2
            / ((1 + beta * coordinate) * (1 + beta * remaining) ** 2))


def barrier_checks(beta, total, lower, upper):
    require(0 < lower < total / 3 < upper < total,
            "Incorrect coordinate barrier ordering")
    margins = (1 - ratio(beta, total, lower),
               1 - ratio(beta, total, upper))
    require(min(margins) > 0, "Coordinate barrier failed")
    return margins


def cap_weights(theta, excess, left, right, cutoff, branch, row_kind):
    """Independent reconstruction from the two largest original depths.

    Uses only elementary interval extrema; it does not read discovery weights
    or import the primary geometry code.
    """
    total = 3 + excess
    depth = total - 1
    require(branch in ("low", "high"), "Unknown second-depth branch")
    require(row_kind in ("all", "special", "second"), "Unknown contact row kind")
    require(Q(1,2) <= left < right < Q(3,2), "Depth profile outside domain")
    def q(t): return min(Q(1), theta/(1+t))
    def h(t): return theta if t <= 1 else 2*theta/(1+t)
    def truncated(t): return min(Q(1,2),max(Q(0),t))
    second_max = min(right, cutoff if branch == "low" else depth-left)
    if row_kind == "all":
        maximum = 1 + right
        def raw(L): return L-right-second_max-theta
        extra = {"second_depth_upper":second_max}
    elif row_kind == "special":
        pivot = sorted((left, depth/2, right))[1]
        old_maximum = min(pivot,depth-pivot)+q(pivot)
        maximum = min(old_maximum, cutoff+q(left)) if branch == "low" else old_maximum
        def raw(L):
            options = [Q(0),1+left-h(left),L-2*right-h(right)]
            if branch == "low": options += [L-2*cutoff-h(left)]
            return max(options)
        extra = {"original_upper":old_maximum,"unimodal_maximizer":pivot}
    else:
        require(branch == "high" and left >= cutoff, "Second row in wrong branch")
        maximum = right+q(cutoff)
        def raw(L): return max(Q(0),1+cutoff-h(cutoff),L-right-second_max-h(second_max))
        extra = {"second_depth_upper":second_max}
    lower0,lower1=truncated(raw(Q(3))),truncated(raw(total))
    require(0 <= lower0 <= lower1 <= Q(1,2) and lower1-lower0 <= excess,
            "Endpoint conditions for monotone Lipschitz cap")
    require(0 < maximum < 3 and 3-maximum-lower0 > 0,"Invalid comparison vector")
    weights = [maximum,total-maximum-lower1,lower1]
    require(min(weights) >= 0 and sum(weights)==total,"Invalid fixed tangent weights")
    return weights,{"M":maximum,"m_at_3":lower0,"m_at_Lstar":lower1,"Lstar":total,**extra}


def solve_two_by_two(a, b, c, d):
    # Independent elimination for [a b; c d] * [mu nu]^T = [1 1]^T.
    require(a != 0, "Singular first dual pivot")
    pivot = d - c * b / a
    require(pivot != 0, "Singular second dual pivot")
    nu = (1 - c / a) / pivot
    mu = (1 - b * nu) / a
    require(a * mu + b * nu == 1 and c * mu + d * nu == 1,
            "Dual multiplier elimination failed")
    return mu, nu


def dual_check(beta, excess, cap, weights, tangent, lower, upper):
    total = 3 + excess
    require(0 <= cap < excess, "Invalid diagonal cap")
    require(len(tangent) == 3 and all(t > 0 for t in tangent),
            "Invalid rational tangent point")
    barrier_checks(beta, total, lower, upper)
    r = [weights[j] / tangent[j] ** 2 for j in range(3)]
    s = [1 / (tangent[j] * (1 + beta * tangent[j])) for j in range(3)]
    mu, nu = solve_two_by_two(r[0], s[0], r[2], s[2])
    require(mu > 0 and nu > 0, "Nonpositive dual multiplier")
    derivative = 1 - mu / lower + nu * beta / (1 + beta * total / 3)
    require(derivative > 0, "Dual monotonicity in total coordinate sum")
    residual = [1 - mu * r[j] - nu * s[j] for j in range(3)]
    correction = sum(min(residual[j] * (lower - tangent[j]),
                         residual[j] * (upper - tangent[j]))
                     for j in range(3))
    T = (multiply((1 + beta * t) / t for t in tangent)
         / (1 + beta * (total - cap) / 3) ** 3)
    require(T > 0, "Logarithmic dual ratio must be positive")
    C = (sum(tangent) + mu * sum(w / t for w, t in zip(weights, tangent))
         + correction - (total - cap) - mu * (3 - beta * cap))
    margin = C + nu * (T - 1) / T
    require(margin > 0, "Rational diagonal certificate failed")
    return {"margin": margin, "mu": mu, "nu": nu,
            "L_derivative_lower_bound": derivative,
            "epsilon": residual, "eta": correction, "T": T, "C": C}


def interpolated_bernstein(values, degree):
    """Recover Bernstein coefficients from f(j/degree), independently.

    Forward differences give Newton's exact interpolation formula in
    the variable degree*t. Converting its falling-factorial terms to
    powers and then using the Bernstein identity for each monomial
    produces the coefficient vector. The primary code instead expands
    the original formula in the unscaled variable.
    """
    require(len(values) == degree + 1, "Interpolation length mismatch")
    if degree == 0:
        return values[:]
    current = values[:]
    differences = []
    while current:
        differences.append(current[0])
        current = [current[i + 1] - current[i] for i in range(len(current) - 1)]
    powers = [Q(0)] * (degree + 1)
    falling = [Q(1)]
    for k in range(degree + 1):
        factor = differences[k] / factorial(k)
        for j, coefficient in enumerate(falling):
            powers[j] += factor * coefficient
        if k < degree:
            following = [Q(0)] * (len(falling) + 1)
            for j, coefficient in enumerate(falling):
                following[j] -= k * coefficient
                following[j + 1] += degree * coefficient
            falling = following
    return [sum(powers[j] * Q(comb(i, j), comb(degree, j))
                for j in range(i + 1)) for i in range(degree + 1)]


def bernstein_value(coefficients, t):
    degree = len(coefficients) - 1
    return sum(coefficient * comb(degree, j) * t ** j * (1 - t) ** (degree - j)
               for j, coefficient in enumerate(coefficients))


def audit_cells(record, left, right, formulas, degrees, strict=()):
    cells = record["cells"]
    require(cells, "Empty continuous-domain cover")
    cursor = left
    independent_count = 0
    primary_count = 0
    smallest = None
    for index, cell in enumerate(cells):
        lo, hi = rational(cell["lo"]), rational(cell["hi"])
        require(lo == cursor and lo < hi <= right,
                "Discontinuous or out-of-range polynomial cover")
        require(set(cell["bernstein"]) == set(degrees),
                "Wrong polynomial names in certificate cell")
        evaluation_cache = {}

        def evaluate(t):
            g = lo + (hi - lo) * t
            if g not in evaluation_cache:
                evaluation_cache[g] = formulas(g)
            return evaluation_cache[g]

        for name, degree in degrees.items():
            nodes = [Q(j, degree) for j in range(degree + 1)] if degree else [Q(0)]
            values = [evaluate(t)[name] for t in nodes]
            rebuilt = interpolated_bernstein(values, degree)
            require(all(x >= 0 for x in rebuilt),
                    f"Independent Bernstein negativity: cell {index}, {name}")
            if name in strict:
                require(all(x > 0 for x in rebuilt),
                        f"Strict polynomial positivity failed: {name}")
            primary = [rational(x) for x in cell["bernstein"][name]]
            require(0 <= len(primary) - 1 <= degree,
                    "Recorded polynomial exceeds proven degree bound")
            require(all(x >= 0 for x in primary), "Negative recorded coefficient")
            # A polynomial of degree <=degree is determined by these nodes.
            for t, value in zip(nodes, values):
                require(bernstein_value(rebuilt, t) == value,
                        "Independent interpolation identity failed")
                require(bernstein_value(primary, t) == value,
                        "Recorded polynomial differs from displayed formula")
            independent_count += len(rebuilt)
            primary_count += len(primary)
            minimum = min(rebuilt)
            smallest = minimum if smallest is None else min(smallest, minimum)
        cursor = hi
    require(cursor == right, "Polynomial cover misses final endpoint")
    require(record["leaf_count"] == len(cells), "Cell count mismatch")
    return {"closed_cells": len(cells), "independent_coefficients": independent_count,
            "recorded_coefficients": primary_count, "minimum": smallest}


def envelope_check(record, beta, E, excess, d, A, slope, lower, upper):
    q = excess - d
    require(0 < d < excess <= E and 0 < q < E and slope >= 0,
            "Envelope parameter domain")
    require(d < lower < 1 and 1 + E / 3 < upper < 3 + E,
            "Envelope coordinate domain")
    barrier_checks(beta, 3 + E, lower, upper)
    variance_upper = Q(3, 4) * (upper - lower) ** 2
    require(variance_upper < 1, "Variance compact bound")
    amin = (1 + beta) * (1 + 2 * beta) / 2
    dmax = (1 + beta * (1 + E / 3)) ** 3 - beta ** 3
    monotonicity = 24 * amin ** 2 - dmax ** 2
    require(monotonicity > 0, "Variance obstruction is not monotone")
    positive_V = beta ** 2 - d * dmax
    require(positive_V > 0, "Nonpositive product-variance coefficient")
    expected = {"beta": beta, "E": E, "e": excess, "d": d, "A": A,
                "b": slope, "ell": lower, "u": upper, "q": q}
    require({k: rational(v) for k, v in record["params"].items()} == expected,
            "Envelope record parameter mismatch")
    require(len(record["pieces"]) == 2, "Envelope must have two complete pieces")
    degrees = {"V": 3, "U": 5, "V_minus_U": 5, "Z": 9, "squared_margin": 21}
    results = []
    for piece, (left, right) in enumerate(((Q(0), q), (q, E))):
        def formulas(g):
            s = 3 + g
            mean = s / 3
            t = 1 + beta * mean
            D = t ** 3 - beta ** 3
            a = (mean * t ** 3 - beta ** 2 * t) / 2
            B = t ** 3 * (mean ** 3 - 1)
            symmetric2 = s ** 2 / 3
            H = A if piece == 0 else A - slope * (g - q)
            V = beta ** 2 - d * D
            U = 2 * (1 + beta * s + beta ** 2 * symmetric2
                     + D * (-d * symmetric2 + d ** 2 * s - d ** 3 - H))
            Z = a * U - B * V
            return {"V": V, "U": U, "V_minus_U": V - U, "Z": Z,
                    "squared_margin": 54 * V * Z ** 2 - D ** 2 * U ** 3}

        results.append(audit_cells(record["pieces"][piece], left, right,
                                   formulas, degrees))
    return {"pieces": results, "variance_upper": variance_upper,
            "monotonicity_margin": monotonicity, "strict_V_margin": positive_V}


def pair_check(record, beta, excess, d, A, slope, C, k):
    q = excess - d
    require(C - k * d > 0 and A - slope * d > 0 and k >= 0,
            "Pair or row coefficient loses positivity")
    expected = {"beta": beta, "e": excess, "d": d, "A": A, "b": slope,
                "C": C, "k": k, "q": q}
    require({name: rational(value) for name, value in record["params"].items()} == expected,
            "Pair record parameter mismatch")

    def formulas(delta):
        s = 3 + q + delta
        c = C - k * delta
        R = A - slope * delta
        N = d * c + R
        Y = s * c - N
        barrier = ((c + beta * N) * (2 * c + beta * Y) ** 2
                   - (1 + beta * s / 3) ** 3 * N * Y ** 2)
        return {"positive_c": c, "positive_row": R, "above_mean": 3 * N - s * c,
                "below_sum": Y, "coordinate_barrier": barrier}

    degrees = {"positive_c": 1, "positive_row": 1, "above_mean": 2,
               "below_sum": 2, "coordinate_barrier": 8}
    return audit_cells(record, Q(0), d, formulas, degrees,
                       strict=("positive_c", "positive_row", "below_sum"))


def vertex_check(record, theta, d, caps, A, slope, C, k, lower):
    require(len(caps)==4 and 0 <= min(caps) <= max(caps)==d < lower,
            "Incorrect deficit-box parameters")
    require(A-slope*d > 0 and C-k*d > 0,"Amplification positivity premise")
    vertices=list(product(*[(d-cap,d) for cap in caps]))
    recorded={tuple(rational(x) for x in item["vertex"]):item for item in record["vertices"]}
    require(set(recorded)==set(vertices) and len(record["vertices"])==16,
            "Missing, duplicate or extra amplification vertex")
    require([rational(x) for x in record["caps"]]==caps,"Recorded diagonal caps differ")
    margins=[]
    for point in vertices:
        row_values=[]
        for i in range(4):
            outside=[point[j] for j in range(4) if j!=i]
            quadratic=sum(outside[j]*outside[t] for j in range(3) for t in range(j+1,3))
            row_values.append(A-slope*point[i]+(C-k*point[i])*sum(outside)
                              +(lower-d)*quadratic+multiply(outside))
        require(min(row_values)>0,"Nonpositive amplification row")
        margin=16*multiply(row_values)-theta**4
        require(margin>0,"Amplification vertex failed")
        item=recorded[point]
        require([rational(x) for x in item["U"]]==row_values,"Recorded row values differ")
        require(rational(item["margin"])==margin,"Recorded vertex margin differs")
        margins.append(margin)
    return {"vertices":16,"minimum_margin":min(margins)}


def audit_cover(profiles,cutoff,theta):
    require(cutoff >= 0,"Negative second-depth cutoff")
    result={}
    for branch in ("low","high"):
        intervals=sorted((rational(x["lo"]),rational(x["hi"])) for x in profiles if x["branch"]==branch)
        start=Q(1,2) if branch=="low" else max(Q(1,2),cutoff)
        require(intervals or branch=="high","No low-depth cover")
        if not intervals: continue
        require(intervals[0][0]==start,"Wrong initial depth endpoint")
        reached=start
        for left,right in intervals:
            require(start<=left<right and left<=reached,"Gap in continuous depth cover")
            reached=max(reached,right)
        require((1+reached)**2>3*theta,"Missing maximal-depth endpoint")
        result[branch]={"start":start,"end":reached,"interval_count":len(intervals)}
    require("high" in result or cutoff>=result["low"]["end"],"Missing nonempty high branch")
    return result


def audit(params_path,certificate_directory):
    raw_params=params_path.read_bytes()
    config=json.loads(raw_params)
    p={name:rational(value) for name,value in config["global"].items()}
    theta,excess,beta,E,lower,upper,cutoff=[p[name] for name in
        ("theta","e","beta","E","ell","upper","B")]
    require(1<theta<2 and beta>0 and 0<excess<=E<Q(1,2),"Invalid global parameters")
    global_barriers=barrier_checks(beta,3+E,lower,upper)
    profiles=config["bins"]
    require(profiles,"Empty analytic certificate")
    require(all(rational(x["B"])==cutoff for x in profiles),"Cutoff mismatch")
    coverage=audit_cover(profiles,cutoff,theta)
    results=[];dual_count=0
    for index,data in enumerate(profiles):
        left,right=rational(data["lo"]),rational(data["hi"])
        branch=data["branch"]
        d,A,slope,C,k=[rational(data[name]) for name in ("d","A","b","C","k")]
        require(slope>=0 and k>=0,"Negative coefficient slope")
        filename=certificate_directory/f"profile_{index:03d}.json"
        raw_record=filename.read_bytes();record=json.loads(raw_record)
        require(record["index"]==index and rational(record["lo"])==left
                and rational(record["hi"])==right and record["branch"]==branch
                and rational(record["B"])==cutoff,"Profile identity mismatch")
        keys=["all","special"]+(["second"] if branch=="high" else [])
        require(set(data["certs"])==set(keys),"Wrong diagonal certificate collection")
        row_duals=[];diagonal_caps={}
        for key in keys:
            weights,geometry=cap_weights(theta,excess,left,right,cutoff,branch,key)
            supplied=data["certs"][key]
            require([rational(x) for x in supplied["w"]]==weights,"Discovery weights differ")
            cap=rational(supplied["d"]);diagonal_caps[key]=cap
            for name,value in geometry.items():
                require(rational(record["geometry"][key][name])==value,"Geometric cap mismatch")
            tangent=[rational(t) for t in supplied["t"]]
            result=dual_check(beta,excess,cap,weights,tangent,lower,upper)
            primary=record["diagonals"][key]
            require([rational(w) for w in primary["weights"]]==weights,"Recorded dual weights differ")
            require(rational(primary["d"])==cap,"Recorded diagonal cap differs")
            for name in ("margin","mu","nu","eta","T","C"):
                require(rational(primary[name])==result[name],"Recorded dual value mismatch")
            row_duals.append(result);dual_count+=1
        require(diagonal_caps["all"]==d,"Row shift must equal common cap")
        caps=[min(d,diagonal_caps["special"]),
              min(d,diagonal_caps.get("second",d)),d,d]
        require([rational(x) for x in data["caps"]]==caps,"Wrong deficit box")
        envelope=envelope_check(record["envelope"],beta,E,excess,d,A,slope,lower,upper)
        pair=pair_check(record["pair"],beta,excess,d,A,slope,C,k)
        vertices=vertex_check(record["amplification"],theta,d,caps,A,slope,C,k,lower)
        result={"index":index,"interval":[left,right],"branch":branch,"status":"PASS",
                "dual_minimum_margin":min(x["margin"] for x in row_duals),
                "dual_minimum_L_derivative":min(x["L_derivative_lower_bound"] for x in row_duals),
                "envelope":envelope,"pair":pair,"amplification":vertices,
                "record_sha256":hashlib.sha256(raw_record).hexdigest()}
        results.append(result)
        print(f"PASS independent profile {index:03d} {branch}",flush=True)
    return {"status":"PASS","scope":"Analytic two-depth authorization; finite theorem separate",
            "method":"Independent interval extrema, rational dual elimination, forward-difference polynomial reconstruction, and box vertices",
            "parameter_sha256":hashlib.sha256(raw_params).hexdigest(),"coverage":coverage,
            "profile_count":len(profiles),"dual_count":dual_count,"vertex_count":16*len(profiles),
            "global_coordinate_margins":global_barriers,
            "minimum_dual_margin":min(r["dual_minimum_margin"] for r in results),
            "minimum_dual_L_derivative":min(r["dual_minimum_L_derivative"] for r in results),
            "minimum_vertex_margin":min(r["amplification"]["minimum_margin"] for r in results),
            "independent_polynomial_coefficients":sum(sum(x["independent_coefficients"] for x in r["envelope"]["pieces"])+r["pair"]["independent_coefficients"] for r in results),
            "recorded_polynomial_coefficients":sum(sum(x["recorded_coefficients"] for x in r["envelope"]["pieces"])+r["pair"]["recorded_coefficients"] for r in results),
            "profiles":results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--params", required=True, type=Path)
    parser.add_argument("--certificate-directory", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    arguments = parser.parse_args()
    result = audit(arguments.params, arguments.certificate_directory)
    arguments.output.parent.mkdir(parents=True, exist_ok=True)
    arguments.output.write_text(json.dumps(normalize_json(result), indent=2) + "\n")
    print(json.dumps(normalize_json({key: value for key, value in result.items()
                                    if key != "profiles"}), indent=2))
