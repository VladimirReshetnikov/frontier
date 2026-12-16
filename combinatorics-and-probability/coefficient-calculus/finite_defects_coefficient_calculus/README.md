# Finite Defects in Combinatorial Coefficient Calculus

**Rational implicit jets, Poisson block laws, and complete Bell asymptotics**

Research continuation prepared for Vladimir Reshetnikov, 14 December 2026.

## Contents and reading guide

- `finite_defects_coefficient_calculus.pdf`: complete paper, with proofs, sharpness examples, source comparison, references, and verification discussion.
- `finite_defects_coefficient_calculus.tex`: standalone LaTeX source. All sections and bibliography are included in this single file; no external images or bibliography database are required.
- `SOURCE_MANIFEST.json`: immutable source commit, source URLs, exact byte counts, Git blob hashes, and SHA-256 digests.
- `VERIFICATION.md`: scope and results of the independent checks.
- `requirements.txt`: Python dependency versions used for the delivered run.
- `code/`: five verification scripts, their JSON reports, and a CSV of numerical Poisson examples.
- `SHA256SUMS`: SHA-256 digests of the delivered files other than this checksum list.

Section 1 compares the paper with the supplied monograph and sets out the attribution boundaries. Sections 2–5 prove rationality and sharp denominator/degree bounds for implicit systems with nilpotent constants, including forcing jets, acyclic systems, homogeneous observables, scalar forest formulas, coefficient recurrences, and finite Newton iteration. Section 6 develops the exact weighted Poisson representation and improves a Stirling-number bound. Section 7 repairs the normalized Bell log-concavity argument. Section 8 gives the full shifted Bell expansion with a uniform remainder. Section 9 describes verification and further questions.

## Principal additions

1. If the constants of a multivariate Lagrange system generate an ideal I with I^q = 0, its solution is rational. With D equal to the determinant of the linear resolvent denominator, the optimal universal fixed-D exponent is 2q−3, for q ≥ 2. The numerator degree is at most d(2q−3). Arity restrictions and homogeneous observables give exact finite optimizations.
2. Every forcing coefficient of total degree r is rational with fixed-D exponent at most 2(q+r)−3 and numerator degree at most d(2(q+r)−3)−r. Acyclic linear dependencies give polynomial solutions and jets with sharp degree bounds.
3. Near-diagonal partial Bell coefficients admit an exact product-Poisson rejection representation. An explicit quadratic collision bound controls both relative counting error and total variation. Mixed factorial moments are dominated by the corresponding independent Poisson moments. Consequences include a uniform growing-deficit estimate, sparse-weight transitions, and exact rejection sampling.
4. Representative marking proves S(n,k) ≤ binom(n,k) k^(n−k)/(n−k+1), with equality exactly when k = 1 or n−k ≤ 1.
5. A complete Hansen-identity argument repairs normalized Bell log-concavity. An explicit Hermite–cumulant rule and contour proof give an all-orders Bell expansion uniform on central shifts of order sqrt(n log n), as well as an absolute local expansion uniform over all nonnegative indices.

These are proved additions to the reviewed monograph. Classical tree/Lagrange formulas, Hansen's criterion, known Poisson triple limits, and classical higher-order Bell asymptotics are explicitly attributed. The work does not claim an exhaustive literature search or global priority for every bound.

## Building the PDF

The delivered PDF was built with Tectonic 0.17.0:

```sh
tectonic finite_defects_coefficient_calculus.tex
```

With a standard TeX Live installation, two runs of `pdflatex` should also suffice:

```sh
pdflatex -interaction=nonstopmode -halt-on-error finite_defects_coefficient_calculus.tex
pdflatex -interaction=nonstopmode -halt-on-error finite_defects_coefficient_calculus.tex
```

The paper uses standard AMS, Latin Modern, geometry, microtype, table, and hyperlink packages. Tectonic may require access to its package cache or package server on the first build.

## Reproducing the computations

Python 3.11 or later is recommended. The delivered run used SymPy 1.14.0 and mpmath 1.3.0; the Bell-defect and Stirling scripts use only the Python standard library.

```sh
python3 -m pip install -r requirements.txt
python3 code/check_nilpotent.py
python3 code/check_inverse_jets.py
python3 code/verify_bell_defects.py
python3 code/check_stirling_bound.py
python3 code/check_bell_saddle.py code/bell_saddle_check.json
```

Each script writes its report beside itself, except the saddle checker, whose output path is supplied explicitly. The Bell-defect script also writes `code/bell_defect_table.csv`. All scripts contain assertions that stop execution on a failed check. The symbolic checks take longer than the standard-library checks.

## Scope

The paper supplies mathematical proofs. The programs provide independent finite exact and high-precision consistency checks; they are not formal proof-assistant certificates. No Lean development was built or modified. The original source files are identified in the manifest and are not duplicated in this archive. The review is focused on the chapters stated in Section 1, not a certification of all claims in the monograph.
