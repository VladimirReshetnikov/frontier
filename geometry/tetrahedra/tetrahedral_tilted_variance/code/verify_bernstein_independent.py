#!/usr/bin/env python3
"""Independently reconstruct the final derivative Bernstein certificates.

Usage: python3 check_new_analytic.py /absolute/path/to/verify_new_bound.py
Requires SymPy. The main exact checker itself requires only standard Python.
This script checks symbolic identities and additional range guards; it does
not re-establish the inherited finite contact theorem.
"""
from pathlib import Path
import hashlib
import importlib.util
import json
import sys
import sympy as sp


def audit(path):
    path = Path(path).resolve()
    spec = importlib.util.spec_from_file_location('reviewed_certificate', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    result = module.audit()
    constants = {key: sp.Rational(value) for key, value in result['constants'].items()}
    s, t = sp.symbols('s t')
    beta, d, b = (constants[name] for name in ['beta', 'd', 'b'])
    denominator = (1+beta*s/3)**3-beta**3
    checks = []
    for label, omega in [('local', constants['WL']), ('global', constants['W0'])]:
        pair_bound = s*s/3-omega*(s-3)/2
        numerator = (1+beta*s+(beta*beta-d*denominator)*pair_bound
                     +(d*d*s-d**3)*denominator)
        derivative_numerator = sp.expand(sp.diff(numerator, s)*denominator
                                          -numerator*sp.diff(denominator, s))
        polynomials = {
            'negative_derivative': -derivative_numerator,
            'derivative_above_minus_b': derivative_numerator+b*denominator**2,
        }
        certificate = result['derivative_bernstein_coefficients'][label]
        low, high = map(sp.Rational, certificate['interval'])
        assert low < high
        for name, polynomial in polynomials.items():
            coefficients = list(map(sp.Rational, certificate[name]))
            degree = len(coefficients)-1
            assert all(coefficient > 0 for coefficient in coefficients)
            reconstructed = sum(coefficients[j]*sp.binomial(degree, j)
                                *t**j*(1-t)**(degree-j)
                                for j in range(degree+1))
            residual = sp.Poly(sp.expand(polynomial.subs(s, low+(high-low)*t)
                                          -reconstructed), t)
            assert residual.is_zero
            checks.append({'piece': label, 'quantity': name, 'degree': degree,
                           'bernstein_identity': 'EXACT ZERO',
                           'minimum_coefficient': str(min(coefficients))})
    assert 0 < constants['lo'] < constants['M'] < constants['hi'] < constants['S']
    assert constants['R'] > constants['G'] > 0
    assert constants['A']-constants['b']*constants['d'] > 0
    assert 1-constants['loss']*constants['E'] > constants['d']*constants['hi']**2
    return {'status': 'PASS independent symbolic identities and exact range checks',
            'source_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
            'main_checker_status': result['status'],
            'bernstein_reconstruction': checks}


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    print(json.dumps(audit(sys.argv[1]), indent=2))
