#!/usr/bin/env python3
"""Independent exact audit of the two final full-product diagonal certificates.

Usage: python3 code/check_diagonals_independent.py \
  verification/final_parameters.json verification/diagonal_certificate.json \
  --output verification/diagonal_independent.json

This implementation imports no certificate producer. It solves the tangent
equations after clearing their denominators, checks contact-vector feasibility
at both actual-sum endpoints, reconstructs every rational dual quantity, and
compares the result with the emitted certificate. Its scope is the rational
certificate; the geometric and convexity lemmas are proved in the paper.
"""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def product(values):
    answer = Q(1)
    for value in values:
        answer *= value
    return answer


def encode(value):
    if isinstance(value, Q):
        return str(value)
    if isinstance(value, dict):
        return {key: encode(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [encode(item) for item in value]
    return value


def audit(parameters, certificate):
    params = parameters.get('diagonals', parameters)
    theta, beta, e, d, ds, cap, caps, ell, upper = (
        Q(params[key]) for key in
        ('theta', 'beta', 'e', 'd', 'd0', 'M', 'Mstar', 'ell', 'u'))
    maximum_sum = 3 + e
    require(1 < theta < Q(5, 3) and beta > 0, 'Target/tilt domain')
    require(0 < ds < d < e, 'Ordered diagonal bounds')
    require(0 < ell < maximum_sum / 3 < upper < maximum_sum,
            'Coordinate barrier order')
    if 'analytic' in parameters:
        for key in ('theta', 'beta', 'e', 'd', 'd0'):
            require(Q(parameters['analytic'][key]) == Q(params[key]),
                    'Analytic/diagonal parameter mismatch: ' + key)

    require(cap > 0 and cap * cap > 3 * theta, 'Uniform contact cap')
    require(cap < 3 and 2 * cap > maximum_sum, 'Uniform cap feasibility')
    sharp_cap = (2 + e) / 2 + theta / (1 + (2 + e) / 2)
    require(caps >= sharp_cap, 'Distinguished upper contact cap')
    endpoint_vectors = {}
    for total in (Q(3), maximum_sum):
        lower = (total + 2) / 3 - theta
        distinguished = [caps, total - caps - lower, lower]
        uniform = [cap, total - cap, Q(0)]
        require(lower > 0, 'Distinguished lower contact cap')
        require(sum(distinguished) == total, 'Distinguished contact sum')
        require(lower <= distinguished[1] <= caps,
                'Distinguished middle contact capacity')
        require(sum(uniform) == total and 0 <= uniform[1] <= cap,
                'Uniform middle contact capacity')
        endpoint_vectors[str(total)] = {
            'uniform': uniform, 'distinguished': distinguished}
    # Both contact vectors are affine in the actual sum; the endpoint checks
    # therefore prove feasibility throughout its entire closed interval.
    displacement = maximum_sum - 3
    for name, derivative in (
            ('uniform', [Q(0), Q(1), Q(0)]),
            ('distinguished', [Q(0), Q(2, 3), Q(1, 3)])):
        v0 = endpoint_vectors['3'][name]
        v1 = endpoint_vectors[str(maximum_sum)][name]
        require([b - a for a, b in zip(v0, v1)] ==
                [displacement * x for x in derivative],
                'Incorrect fixed-weight contact displacement')

    barrier_margins = {}
    for label, boundary in (('lower', ell), ('upper', upper)):
        numerator = (3 + beta * maximum_sum) ** 3 * boundary * (
            maximum_sum - boundary) ** 2
        denominator = 27 * (1 + beta * boundary) * (
            2 + beta * (maximum_sum - boundary)) ** 2
        require(0 < numerator < denominator, 'Coordinate barrier: ' + label)
        barrier_margins[label] = (denominator - numerator) / denominator

    require(certificate['status'] == 'PASS', 'Producer status')
    require(Q(certificate['maximum_sum']) == maximum_sum,
            'Producer maximum sum')
    for key in ('theta', 'beta', 'e', 'd', 'd0', 'M', 'Mstar', 'ell', 'u'):
        require(Q(certificate['parameters'][key]) == Q(params[key]),
                'Producer parameter mismatch: ' + key)

    reconstructed = {}
    for name, bound, reference_key in (
            ('uniform', d, 'uniform_reference'),
            ('distinguished', ds, 'distinguished_reference')):
        weights = endpoint_vectors[str(maximum_sum)][name]
        reference = list(map(Q, params[reference_key]))
        require(len(reference) == 3 and min(reference) > 0,
                'Positive reference triple')
        t0, t1, t2 = reference
        # Solve t_j^2 = mu*w_j + nu*t_j/(1+beta*t_j), j=0,2.
        b0 = t0 / (1 + beta * t0)
        b2 = t2 / (1 + beta * t2)
        cleared_det = weights[0] * b2 - weights[2] * b0
        require(cleared_det > 0, 'Positive cleared tangent determinant')
        mu = (t0 * t0 * b2 - t2 * t2 * b0) / cleared_det
        nu = (weights[0] * t2 * t2 - weights[2] * t0 * t0) / cleared_det
        require(0 < mu < ell and nu > 0, 'Dual multipliers and monotonicity')
        derivatives = [
            (t * t - mu * w - nu * t / (1 + beta * t)) / (t * t)
            for t, w in zip(reference, weights)]
        require(derivatives[0] == derivatives[2] == 0,
                'Outer tangent stationarity')
        correction = sum(min(slope * (ell - t), slope * (upper - t))
                         for t, slope in zip(reference, derivatives))
        log_numerator = product(1 + beta * t for t in reference)
        log_denominator = product(reference) * (
            (3 + beta * (maximum_sum - bound)) / 3) ** 3
        require(log_numerator > 0 and log_denominator > 0, 'Positive log ratio')
        ratio = log_numerator / log_denominator
        constant = sum(reference) + mu * sum(
            w / t for w, t in zip(weights, reference)) + correction
        constant -= maximum_sum - bound + mu * (3 - beta * bound)
        margin = constant + nu * (log_numerator - log_denominator) / log_numerator
        floor = Q(params.get('margin_floors', {}).get(name, '0'))
        require(margin > floor >= 0, 'Strict rational exclusion margin')
        record = {
            'diagonal_bound': bound, 'weights': weights, 'reference': reference,
            'reference_sum': sum(reference),
            'determinant': cleared_det / (t0 * t0 * t2 * t2),
            'mu': mu, 'nu': nu, 'tangent_errors': derivatives,
            'box_correction': correction, 'ratio': ratio,
            'constant': constant, 'margin': margin}
        emitted = certificate['certificates'][name]
        require(emitted['status'] == 'PASS', 'Producer row status')
        for key, value in record.items():
            observed = (list(map(Q, emitted[key])) if isinstance(value, list)
                        else Q(emitted[key]))
            require(observed == value, name + ' certificate mismatch: ' + key)
        reconstructed[name] = dict(record, checked_margin_floor=floor,
                                   floor_surplus=margin - floor)
    return encode({
        'status': 'PASS',
        'scope': 'Independent exact reconstruction of both full-product diagonal certificates; geometric and convexity lemmas remain the mathematical premises proved in the paper.',
        'actual_sum_endpoint_vectors': endpoint_vectors,
        'coordinate_barrier_margins': barrier_margins,
        'certificates': reconstructed})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parameters', type=Path)
    parser.add_argument('certificate', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    parameters_raw = args.parameters.read_bytes()
    certificate_raw = args.certificate.read_bytes()
    result = audit(json.loads(parameters_raw), json.loads(certificate_raw))
    result['input_sha256'] = {
        'parameters': sha256(parameters_raw).hexdigest(),
        'certificate': sha256(certificate_raw).hexdigest(),
        'checker': sha256(Path(__file__).read_bytes()).hexdigest()}
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2) + '\n')
    print('INDEPENDENT DIAGONAL AUDIT PASSED: two exact dual certificates,')
    print('two coordinate barriers, both contact vectors at both sum endpoints.')
