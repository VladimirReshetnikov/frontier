"""Produce a reproducible worked example with complete input/output arrays."""

from dataclasses import asdict
import json
from pathlib import Path

from certificate_eval import (
    Certificate, PrimePowerRing, as_json_number, carry_machine,
    compile_boundary_plan, direct_automaton, evaluate_automaton_blocked,
    evaluate_product,
)


def main():
    root = Path(__file__).resolve().parent
    certificate = Certificate.load(root / "truncated_rank3_rational.json")
    left = [2, -1, 3, 0, -2, 4, 1, -3]
    right = [-1, 2, 0, 3, 1, -2, 5, 1]
    exact, metrics = evaluate_product([certificate] * 3, left, right)
    ring = PrimePowerRing(7, 24)
    modular, _ = evaluate_product([certificate] * 3, left, right, ring)
    machine = carry_machine(forbid_adjacent=True)
    plan = compile_boundary_plan(machine, 3, 2)
    constrained, plan_metrics = evaluate_automaton_blocked(machine, plan, left, right)
    assert constrained == direct_automaton(machine, 3, left, right)
    output = {
        "array_order": "Lexicographic bit strings; first coordinate is the low arithmetic bit for the carry machine.",
        "left": left, "right": right,
        "truncated_tensor_product": {
            "factors": 3,
            "certificate": certificate.name,
            "rank_per_factor": certificate.rank_bound,
            "output": list(map(as_json_number, exact)),
            "logical_metrics": asdict(metrics),
            "prime_power_modulus": ring.modulus,
            "residues": modular,
            "centered_reconstruction": list(map(ring.centered, modular)),
        },
        "addition_with_no_adjacent_carries": {
            "output": list(map(as_json_number, constrained)),
            "plan": plan_metrics,
            "note": "This small prototype uses explicit slice certificates for automaton blocks.",
        },
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()

