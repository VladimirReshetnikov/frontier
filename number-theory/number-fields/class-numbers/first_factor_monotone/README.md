# The first factor of the class number of the p-th cyclotomic field is increasing

Research report prepared by Claude (Anthropic) on 29 November 2026 for the ProveIt project,
`Analysis/GeneralizedRiemannHypothesis`. It has not been peer reviewed.

## What is proved

Let `h_1(p)` be the first factor (relative class number) of the class number of the p-th
cyclotomic field, `G(p) = 2p (p/4π²)^((p-1)/4)` and `r(p) = log(h_1(p)/G(p))`.

* **Theorem 1.2 (monotonicity).** `h_1(p) < h_1(p')` for all primes `19 ≤ p < p'`.
* **Theorem 1.3 (Kummer ratio).** `G(p)/log p < h_1(p) < G(p) log p` for every prime `p ≥ 5`;
  and `|r(p)| ≤ log log p − 0.3846 + (2 log log p + 1)/log p` for `p ≥ 10^6`.
* **Corollary 1.4.** `p ↦ h_1(p)` is injective on the primes `p ≥ 19`.

Background. Ankeny and Chowla (1951) proved monotonicity beyond an ineffective bound;
Pajunen (1977) verified it for `p ≤ 1097`; Fung, Granville and Williams (1992) computed
`h_1(p)` for `p < 3000` and discussed how the statement for all `p ≥ 19` might be proved.
The obstruction was a possible Siegel zero.

## What the results depend on

1. **The input theorem**: every zero of a Dirichlet L-function in the open critical strip has
   real part 1/2 (`LFunction_eq_zero_re` in the Lean development `lsernau/grh-lean`, pinned
   in ProveIt under `Lean/grh`). It is **taken as given and was not rebuilt here**. Only the
   odd characters of prime modulus are used.
2. Published results: the analytic class number formula for `h_1`, the Hadamard
   factorisation and functional equation of `L(s,χ)`, the standard explicit-formula contour
   argument, and the Brun–Titchmarsh inequality of Montgomery and Vaughan (1973).
3. The computations below.

Novelty was checked only by web searches on the date above; this is not a priority claim.

## Files

| Path | Content |
|---|---|
| `first_factor_monotone.tex`, `.pdf` | the report (12 pages) |
| `code/common.py` | the explicit bound functions `rho`, `tau`, `g_U`, `B` of the report |
| `code/exact_h1.py` | exact `h_1(q)` for the 429 odd primes `q < 3000` (Proposition 8.1) |
| `code/enclosures.py` | certified enclosures of `r(q)` for the 78,404 primes `500 ≤ q ≤ 1,000,003` (Proposition 8.2) |
| `code/analytic.py` | decimal values of the closed-form inequalities for `q ≥ 10^6` (Sections 4–7) |
| `code/fft_check.py`, `spot_check.py`, `tail_test.py`, `pp_test.py`, `test_formula.py` | cross-checks that are **not** part of the proof (Remark 8.4) |
| `code/run_all.sh` | reruns everything and rewrites `logs/` |
| `data/h1_exact.txt` | the exact values `h_1(q)`, `q < 3000` |
| `data/enclosures.csv.gz` | `q, S_plus, S_minus, tau, rho, lo, hi` for each prime in the certified range |
| `logs/*.log` | outputs of the scripts as run for this report |
| `MANIFEST.sha256` | checksums |

## Reproducing

Requirements: Python 3 with `numpy`, `mpmath`, `sympy` and `python-flint`; about 1 GB of
memory; about three minutes on one core.

    cd code && ./run_all.sh

Each script ends with a line `... PASSED` or `... FAILED`. The two that the proof uses are
`exact_h1.py` (exact integer arithmetic; the logarithms in part (b) are taken with 60 digits)
and `enclosures.py` (exact primality information; double-precision sums of at most 1000
nonnegative terms; all inequalities checked have margins above 0.5).

To rebuild the PDF: `pdflatex first_factor_monotone` twice.

## Limits

* The report says nothing about Kummer's conjecture `h_1(p) ~ G(p)` itself, about `h^+(p)`,
  or about composite conductors.
* The deduction from the Lean theorem is a conventional proof, not a formalisation.
