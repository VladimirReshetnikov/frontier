# Universality of random symplectic compressions with growing radicals

Research note, 28 November 2026. The two new results are an exact uniform-cross-matrix invariant distribution for arbitrary frame types and an asymptotic total-variation profile for growing cross-slacks at fixed integer offset.

## Contents

- `paper.tex`: self-contained LaTeX manuscript with proofs, scope, and references.
- `paper.pdf`: compiled 8-page manuscript.
- `verify.py`: exact counting algorithm and independent finite enumerators, using only the Python standard library.
- `verification.json`: recorded test counts and rounded numeric examples; internal computations use exact integers and fractions. Infinite products are approximated by finite products with 45 factors for eta and 90 for gamma.
- `verification.log`: output from the successful verification run.
- `SOURCES.md`: source provenance and distinction between inherited and new arguments.

## Reproduce

Run `python3 verify.py` in this directory. This performs exhaustive cross-block and frame checks, then writes `verification.json`. For individual computations, import `tv` from `verify.py` and use `tv(q,n,a,b,u,w)`, where `2*u` and `2*w` are the ranks of the restricted forms. The result is a `fractions.Fraction`. The formulas support arbitrary prime powers; the independent direct enumerator is restricted to prime fields.

Compile the note with `pdflatex -interaction=nonstopmode -halt-on-error paper.tex` twice. Standard TeX Live math and typography packages suffice.

## Status

The mathematical proof is unconditional: it transfers a finite Fourier technique from the GRH development, rather than assuming its conclusion. The note has not been formalized in Lean or independently peer reviewed. The exact triple law is not restricted by the parity of the total dimension; the universality estimate concerns even total dimension, fixed integer offset, and positive cross-slacks. The novelty assessment is relative to the inspected ProveIt article and a limited literature check. No GitHub files were modified.
