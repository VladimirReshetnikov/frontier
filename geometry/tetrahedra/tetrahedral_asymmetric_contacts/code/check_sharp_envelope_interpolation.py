#!/usr/bin/env python3
"""Validate a sharp local-envelope certificate by an independent coefficient method.

Adapted from the independent checker supplied with the local-envelope report.
The only mathematical change is retaining the lower endpoint in C(m).

Unlike the primary verifier, this program obtains Bernstein coefficients by
exact interpolation in the Bernstein basis.  It evaluates the multiplied
inequality directly at six nodes, solves the resulting rational linear
system, and compares all coefficients with the supplied certificate.  It
does not import or call the primary polynomial implementation.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
from hashlib import sha256
import argparse
import json


def solve(matrix, rhs):
    n = len(rhs)
    rows = [list(row)+[value] for row,value in zip(matrix,rhs)]
    assert all(len(row) == n+1 for row in rows)
    for col in range(n):
        pivot = next(r for r in range(col,n) if rows[r][col])
        rows[col],rows[pivot] = rows[pivot],rows[col]
        divisor = rows[col][col]
        rows[col] = [x/divisor for x in rows[col]]
        for r in range(n):
            if r != col:
                factor = rows[r][col]
                rows[r] = [x-factor*y for x,y in zip(rows[r],rows[col])]
    assert all(rows[i][j] == (1 if i == j else 0) for i in range(n) for j in range(n))
    return [row[-1] for row in rows]


def variance_factor(beta, mean_cap, deviation_cap, mean_lower=F(1)):
    product = (1+beta*mean_cap)**3
    denominator = ((1+beta*mean_lower)**3*mean_lower-beta**2*(1+beta*mean_lower)
                   -(product-beta**3)*deviation_cap/3)
    assert denominator > 0
    return 2*product*(mean_cap**2+mean_cap+1)/(3*denominator)


def audit(path):
    data = json.loads(path.read_text())
    p = {key:F(value) for key,value in data['params'].items()}
    beta,E,W0,e,d,A,b = (p[key] for key in ('beta','E','W0','e','d','A','b'))
    assert beta>0 and E>0 and W0>0 and A>0 and b>0
    q = e-d
    assert 0 < q < e <= E
    assert q == F(data['q'])

    # Recheck the global coordinate and variance constants independently.
    ell,u = p['ell'],p['u']
    S = 3+E
    mean_cap = S/3
    assert 0 < d < ell < mean_cap < u < S
    def coordinate_bound_value(x):
        y = (S-x)/2
        return (1+beta*mean_cap)**3*x*y*y/((1+beta*x)*(1+beta*y)**2)
    global_margins = {
        'lower_coordinate_barrier':1-coordinate_bound_value(ell),
        'upper_coordinate_barrier':1-coordinate_bound_value(u),
        'global_variance_rounding':W0-variance_factor(beta,mean_cap,u-1),
    }
    assert all(v > 0 for v in global_margins.values())
    denmin = (1+beta)**3-beta**3
    denmax = (1+beta*mean_cap)**3-beta**3
    assert denmin > 0 and beta*beta-d*denmax > 0

    cells = data['cells']
    assert len(cells) == data['leaf_count'] > 0
    assert F(cells[0]['lo']) == 0 and F(cells[-1]['hi']) == E
    last = F(0)
    results = []
    global_minimum = None
    for index,record in enumerate(cells):
        lo,hi = F(record['lo']),F(record['hi'])
        assert last == lo < hi <= E
        last = hi
        kind = record['kind']
        if kind == 'constant':
            assert hi <= q
        else:
            assert kind == 'linear' and lo >= q

        W = W0
        bootstrap_margins = []
        for step in record['bootstrap']:
            old, H, new = map(F,step)
            assert old == W
            assert H > 0 and H*H >= 2*W*hi/3
            exact_bound = variance_factor(beta,1+hi/3,H,1+lo/3)
            assert new >= exact_bound
            bootstrap_margins.append({'squared_deviation_slack':str(H*H-2*W*hi/3),
                                      'variance_rounding_slack':str(new-exact_bound)})
            W = min(W,new)
        assert W == F(record['W'])

        # Direct evaluation of the degree-at-most-five numerator.
        def numerator(t):
            g = lo+(hi-lo)*t
            s = 3+g
            denominator = (1+beta*s/3)**3-beta**3
            sigma_lower = s*s/3-W*g/2
            line = A if kind == 'constant' else A-b*(g-q)
            return (1+beta*s+beta*beta*sigma_lower
                    +denominator*(-d*sigma_lower+d*d*s-d**3-line))

        degree = 5
        def basis(k,t):
            return comb(degree,k)*t**k*(1-t)**(degree-k)
        nodes = [F(j,degree) for j in range(degree+1)]
        matrix = [[basis(k,t) for k in range(degree+1)] for t in nodes]
        coefficients = solve(matrix,[numerator(t) for t in nodes])
        assert coefficients == [F(x) for x in record['bernstein']]
        assert min(coefficients) > 0
        # Extra exact identities, independent of the interpolation nodes.
        for t in (F(1,7),F(2,7),F(3,7),F(4,7),F(5,7),F(6,7)):
            assert sum((coefficients[k]*basis(k,t) for k in range(degree+1)),F(0)) == numerator(t)
        smallest = min(coefficients)
        global_minimum = smallest if global_minimum is None else min(global_minimum,smallest)
        results.append({'index':index,'lo':str(lo),'hi':str(hi),'kind':kind,
                        'W':str(W),'bootstrap':bootstrap_margins,
                        'independent_bernstein_coefficients':[str(x) for x in coefficients],
                        'smallest_coefficient':str(smallest)})
    assert last == E
    assert global_minimum == F(data['minimum_bernstein_coefficient'])
    return {
        'status':'PASS',
        'method':'Exact direct evaluations and rational interpolation in the degree-five Bernstein basis; no primary polynomial functions used.',
        'source_certificate_sha256':sha256(path.read_bytes()).hexdigest(),
        'scope':'Verifies all exact local variance bounds and polynomial envelopes, conditional on the transformed-product and variance lemmas.',
        'parameters':{key:str(value) for key,value in p.items()},
        'global_positive_margins':{key:str(value) for key,value in global_margins.items()},
        'positive_substitution_coefficient_margin':str(beta*beta-d*denmax),
        'cell_count':len(results),
        'continuous_interval_covered':['0',str(E)],
        'minimum_bernstein_coefficient':str(global_minimum),
        'cells':results,
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate',type=Path)
    parser.add_argument('--output',type=Path)
    args = parser.parse_args()
    result = audit(args.certificate)
    text = json.dumps(result,indent=2)+'\n'
    if args.output: args.output.write_text(text)
    summary = {key:value for key,value in result.items() if key != 'cells'}
    print(json.dumps(summary,indent=2))
