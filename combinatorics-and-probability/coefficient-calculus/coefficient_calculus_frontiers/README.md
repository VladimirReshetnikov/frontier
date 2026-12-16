# Finite Error Bounds and Asymptotic Structure in Combinatorial Coefficient Calculus

Research continuation prepared for Vladimir Reshetnikov, December 14, 2026.

## Read the paper

`coefficient_calculus_frontiers.pdf` is the compiled paper.
`coefficient_calculus_frontiers.tex` is the complete mathematical source.
The only additional input required to compile it is the included `lattice_correction.pdf` figure.
The source does not depend on the ProveIt monograph's external notation files.

The paper develops four extensions of the specified monograph:

1. A finite Poisson-conditioning inequality, an explicit coefficient normalizer bound, and a joint Poisson approximation with error O(r/n) for weighted partitions throughout r=o(n).
2. An explicit activity expansion and finite error certificate near the diagonal; the critical first correction; a Stirling-triangle ratio; and a necessary lattice correction to literal conjecture formulations in the inspected 2016 Arratia–DeSalvo preprint.
3. A complete uniform Bell expansion with a finite Hermite rule, rational shifted coefficients, proof of all remainder estimates, and consequences for Bell ratios.
4. A global compact-uniform iteration expansion for entire f(t)=t exp(g(t)), with local inverse coefficients, and a classification of polynomial cancellations in the Cayley tree series.

Appendix A repairs two elementary arguments in the source monograph, including a counterexample to the stated intermediate log-concavity lemma.

The paper distinguishes these refinements from their classical antecedents. No claim of global priority for Poisson assembly limits, Bell asymptotics, tree polynomials, or Lagrange inversion is made. Statements about the old conjectures explicitly concern arXiv:1606.04642v2, not an assertion of their present open status.

## Compile

Use a normal TeX Live installation with latexmk:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error coefficient_calculus_frontiers.tex
```

Alternatively, run `pdflatex` three times to resolve the contents, cross-references, and bibliography.

## Reproduce the checks

Python dependencies: mpmath and sympy. Matplotlib is needed only to regenerate the figure. The included requirements file lists these packages.

```sh
python -m pip install -r requirements.txt
python verify_partitions.py --output partition_checks.json
python verify_bell.py --output bell_checks.json
python verify_inverse.py > verification_inverse.json
```

Optional figure regeneration:

```sh
python verify_partitions.py --output partition_checks.json --figure lattice_correction.pdf
```

## What was verified

The recorded JSON files were generated successfully from the included scripts.

- Partition checks: 18 exact rational Bell/profile cases, 73 positive profiles, six centered-conditioning cases, 20 critical table rows, and 20 numerical checks of the explicit finite second-correction error bound.
- Bell checks: exact Bell integers through 2234, an independent recurrence at 31 indices, symbolic correction identities through C2 and Hermite order four, six zero-shift rows, six ratio/curvature rows, and 15 central-shift examples.
- Inverse checks: 1000 exact rational assertions; global numerical examples at t=2 and t=2i through iteration 96, at 140-digit precision.

Finite exact calculations and symbolic checks are not proofs of the analytic theorems. The latter have mathematical proofs in the paper. Floating-point calculations are not interval-certified. No Lean or other proof-assistant formalization is claimed.

## Archive contents

- Complete TeX and compiled PDF.
- Lattice-correction figure as vector PDF.
- Three verification scripts and their JSON outputs.
- This README, requirements, and `SOURCES.md` with source provenance.
- `SHA256SUMS.txt` records checksums of the included substantive files.

The original monograph and downloaded research papers are not duplicated in this archive; their verified source URLs appear in `SOURCES.md` and in the bibliography.
