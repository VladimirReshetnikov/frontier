"""Produce an exact, machine-readable certificate for the worked examples.

The explicit small arithmetic domain supplies ground-truth moments only.
The circuit example uses the replica compiler and the reference CNF counter.
No asymptotic speed of the imported counter is claimed for this program.
"""

import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

from cnf import CircuitBuilder
from distribution import JointCounter
from moments import projector_coefficients, reconstruct, recover_histogram
from projected import ProjectedCounter


def rational(value):
    value = Fraction(value)
    return value.numerator if value.denominator == 1 else str(value)


def certificate():
    domain = [(x, y) for x in range(-4, 5) for y in range(-3, 4)
              if x + 2*y >= -2]
    fibers = Counter((x**3 - 7*x + y, y*y) for x, y in domain)
    spectrum = reconstruct(lambda j: sum(a**j for a in fibers.values()))

    left = CircuitBuilder(3)
    a = left.and_gate(1, 2)
    right = CircuitBuilder(3)
    b = right.xor_gate(1, 2)
    left_count = ProjectedCounter(left.formula(), (a,))
    right_count = ProjectedCounter(right.formula(), (b,))
    joint = JointCounter(left_count, right_count)
    return {
        "convention": "Polynomial coefficient arrays are in ascending degree order.",
        "cubic_example": {
            "domain_points": len(domain),
            "positive_moments": list(spectrum.positive_moments),
            "spectrum_size": spectrum.degree,
            "annihilator": [rational(c) for c in spectrum.annihilator],
            "fiber_indicator": [rational(c) for c in projector_coefficients(spectrum)],
            "squared_residual": rational(spectrum.residual),
            "projected_count": spectrum.image_size,
            "histogram": recover_histogram(spectrum),
        },
        "uniform_seed_circuits": {
            "input_bits_per_circuit": 3,
            "left_function": "input[0] AND input[1]",
            "right_function": "input[0] XOR input[1]",
            "left_positive_moments": list(left_count.spectrum.positive_moments),
            "right_positive_moments": list(right_count.spectrum.positive_moments),
            "joint_histogram": [
                {"left_multiplicity": a, "right_multiplicity": b, "visible_words": c}
                for (a, b), c in sorted(joint.histogram.items()) if c
            ],
            "normalizers": [joint.left_total, joint.right_total],
            "total_variation": str(joint.total_variation()),
            "maximal_agreement_probability": str(1-joint.total_variation()),
            "coupling_ticket_totals_D_W_R": list(joint.coupling_ticket_totals()),
            "initial_strictly_mixed_queries": joint.oracle_calls,
        },
    }


if __name__ == "__main__":
    result = json.dumps(certificate(), indent=2, sort_keys=True) + "\n"
    Path(__file__).with_name("example_certificate.json").write_text(result, encoding="utf-8")
    print(result, end="")
