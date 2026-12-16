# Finite Landau off-axis continuation: research package

**Source snapshot:** `VladimirReshetnikov/RH`, commit `161683ec208cf08df64e35d3e159e0d74dd7407f`.

**Status:** conditional design and finite arithmetic proofs, not a proof of RH in iPRA. Existing theorem status is from the repository source and claim ledger. The added Lean file is an unbuilt implementation candidate; it has not been kernel-checked. No repository files were modified and no attempt was made to combine or port the 4.32 and 4.35 projects.

## Contents

- `report.tex`, `report.pdf`: full research report, including the real-foot modulus bound, normalization, rescaled-tail and degree-down proofs, two-mesh schedule, exact final interfaces, and remaining obligations.
- `LandauOffAxisResearch.lean`: three proposed object-level lemmas (`transfer_unit`, `root_modulus_of_log_margin`, `forward_window_bound`), with private unit-denominator arithmetic helpers and `#print axioms` checks. Imports are taken from the existing iPRA project. No `sorry` or new `axiom` is intentionally present. The final table-specific, scaled-tail, phase-lower, clock, and schema derivations are not implemented in this candidate.
- `interface.md`: concrete final schema, the exact `closedNum`/`closedDen` used by the vertical consumer, and a checklist of remaining source hypotheses and replacement interfaces.
- `parameter_schedule.py`: exact arithmetic checks of the lower-only clock estimate and finite regression tests. The checks are not object-level PRA derivations and do not validate any number-theoretic input.
- `verification.txt`: output of the default Python run, with additional validation status.

## Reproduce

```sh
pdflatex -interaction=nonstopmode -halt-on-error report.tex
pdflatex -interaction=nonstopmode -halt-on-error report.tex
python3 parameter_schedule.py --stages 3 --budget 64 --radius-offset 8
```

To test the Lean candidate in a local checkout, use the **existing** PRA project's pinned toolchain and build environment. From the directory containing the PRA `lakefile` (normally `pra/Derivations/Lean`), copy the candidate to `IPRADerivations/AnalyticNumberTheory/GRH/Completion/LandauOffAxisResearch.lean`, build its imports with the existing project instructions, then run:

```sh
lake env lean IPRADerivations/AnalyticNumberTheory/GRH/Completion/LandauOffAxisResearch.lean
```

The command is a proposed validation procedure, not a report of a successful run. Inspect the types and `#print axioms` output. Fix any namespace, normalization, or tactic elaboration issues in the pinned Lean 4.32 environment before importing the candidate. Do not import the Mathlib GRH code into this project.

## Recommendation

Prioritize the normalized real-foot supplier and the scaled-tail/degree-down proof, then the mass-based vertical chart cap, phase lower bound, clock and refined schema. The outer mesh is chosen from uniform centre constants; the inner transport mesh is chosen later from local pole separation and fixed chart geometry. The real precision is last. The horizontal option remains a fallback if a complex-start source certificate and a phased version of the real window engine can be proved.
