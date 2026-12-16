# Cycle Surplus, Digit Lifting, and Smaller Constants for Subexponential SAT Solving

Research prepared for Vladimir Reshetnikov, 14 December 2026.

## Read the paper

`subexponential_sat_cycles.pdf` is the complete paper.
`subexponential_sat_cycles.tex` is its complete LaTeX source; it uses the
included `figures/density_coefficients.pdf`. There are no external TeX
section files or bibliography databases to fetch.

## Main results

For a normalized formula, let `L` be the literal occurrences, `n` the
occurring variables, `m` the nonempty clauses, and `c` the incidence
components. Its cycle surplus is `beta = L - n - m + c`.

1. **Decision in cycle surplus.** SAT can be decided in
   `poly(input length) * 2^{O(beta / sqrt(log beta))}` time and polynomial
   space. A separate cached implementation has explicit simultaneous
   leading time/space coefficients `15.2065316169...` and `14.7159983389...`.
2. **Exact counting with digit polynomials.** Integer core contractions
   preserve multiplicities. A radix-polynomial lift separates local
   integer height from the finite ring's coefficient precision. Using
   implicit blocks gives the same polynomial-space cycle dependence for
   exact counting whenever `L = O(beta^(19/10))`. In particular this
   includes `beta = L^(3/4)`.
3. **Smaller explicit contraction constants.** A cyclic 16-group menu,
   joint time/space selector, and fully charged schedule give the pair
   `(10.137687744571215..., 9.810665559262466...)` per normalized wire.
   A control with the previous matrix backend and a separate lower-memory
   variant are also certified.
4. **A fixed-density consequence.** For connected exact-3-CNF with
   `m = d*n`, fixed `d > 1/2`, the exact-counting exponent coefficient on
   `n / sqrt(log2 n)` becomes `C_T * (3*d - 3/2)`. At `d=1` this is
   `15.20653...`, versus the reviewed explicit direct literal coefficient
   `31.01017...`. These are upper-bound comparisons, not benchmarks.

The general variable-only exponent order is unchanged. The new results
use the cited tensor contraction and matrix multiplication theorems as
mathematical inputs. They are not a new Lean or Rocq development and the
Python code is not an implementation of the full asymptotic SAT solver.
See `PROOF_STATUS.md` for the dependency and verification boundaries.

## Reproduce the finite checks

Use Python 3.10 or later, with its standard library. Run from this folder:

```sh
python3 code/check_cycle_surplus.py --output results/cycle_surplus_checks.json
python3 code/verify_cyclic16.py --control --alternate --output results/cyclic16_checks.json
```

The first command checks graph semantics, exact multiplicities, digit
recovery and implicit entries against direct enumeration. The supplied
run passed 936 formula/threshold cases, 300 weighted lifts, and 550
implicit-entry checks. Of the weighted lifts, 293 require carries.

The second command reconstructs and exhausts the exact finite support
certificates, then checks the schedule with rational interval arithmetic.
It checks 130,335,625 support triples per main 16-group variant after
cyclic symmetry reduction. It is the more expensive check. All three
rows passed; the JSON preserves exact maxima and witnesses. Decimal
approximations do not decide whether a check passes. Runtime fields in
regenerated JSON, if any, naturally depend on the machine.

## Build the PDF

The supplied PDF was built with the bundled Tectonic engine:

```sh
tectonic --keep-logs subexponential_sat_cycles.tex
```

A complete TeX Live installation can also use:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error subexponential_sat_cycles.tex
```

The included figure is sufficient for either build. To regenerate it,
install NumPy and Matplotlib and run `python3 code/make_figure.py`.

## Contents

- `code/cycle_surplus.py`: small reference tensor graph compiler,
  Boolean and exact core elimination, connected blocks, bipartization,
  digit encoding and entry queries.
- `code/check_cycle_surplus.py`: exhaustive small-formula and seeded
  weighted semantic checks.
- `code/verify_cyclic16.py`: exact integer/rational support and schedule
  verifier, including the control and lower-memory variants.
- `code/make_figure.py`: reproduction of the coefficient plot.
- `results/`: the successful verification records.
- `figures/`: publication figure in PDF and PNG.
- `source_manifest.json`: pinned repositories, source paths and relevant
  Git blob IDs.
- `artifact_checksums.sha256`: checksums of the supplied deliverable files.

The source manifest and bibliography distinguish manuscript bounds from
formalization-scope bounds. No external proof-assistant builds were rerun.
