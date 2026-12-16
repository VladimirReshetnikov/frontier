"""Exact rational checks of the elementary harmonic bound in the audit.

This is a regression/checking artifact, not an iPRA proof and not a proof of
the root-of-unity specialization theorem. The general proof is in the report.
"""
from fractions import Fraction
from math import ceil
import json


def harmonic_cutoff(rho, delta, B):
    assert rho > 0 and delta > 0 and B >= 0
    L = 1 + ceil(1 / rho)
    t = 1 + (2 * B / delta).__floor__()
    return L, t, L * 2**t


def root_radius(p, h):
    assert h >= 1
    return Fraction(1, (p-1)*p**(h-1))


def run():
    totient_checks = 0
    for p in (2, 3, 5, 7, 11):
        for h in range(1, 80):
            assert (p-1)*p**(h-1) >= 2**(h-1) >= h
            totient_checks += 1

    block_checks = 0
    for L in range(1, 15):
        for i in range(9):
            a, b = L*2**i, L*2**(i+1)
            block = sum((Fraction(1, h+1) for h in range(a, b)), Fraction(0))
            assert block >= Fraction(1, 2)
            block_checks += 1

    exact_cases = []
    for rho in (Fraction(1), Fraction(1, 2), Fraction(2, 3), Fraction(3, 2)):
        for delta in (Fraction(1), Fraction(1, 2), Fraction(1, 3)):
            for B in (Fraction(0), Fraction(1, 4), Fraction(1)):
                L, t, H = harmonic_cutoff(rho, delta, B)
                assert Fraction(delta*t, 2) > B
                for p in (2, 3, 5):
                    assert root_radius(p, L) < rho
                    tail = sum((Fraction(1, h+1) for h in range(L, H)), Fraction(0))
                    assert delta*tail > B
                    exact_cases.append(dict(p=p, rho=str(rho), delta=str(delta), B=str(B), L=L, t=t, H=H))
    return {
        'status': 'passed exact rational checks',
        'totient_checks': totient_checks,
        'dyadic_block_checks': block_checks,
        'harmonic_cases': len(exact_cases),
        'maximum_checked_H': max(c['H'] for c in exact_cases),
        'proof_status': 'finite sample checks only; see effectivity_audit.md for the general argument',
        'cases': exact_cases,
    }


if __name__ == '__main__':
    from pathlib import Path
    result=run()
    output=Path(__file__).resolve().parent.parent/'artifacts'/'finite_bound_checks.json'
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='cases'},indent=2))
