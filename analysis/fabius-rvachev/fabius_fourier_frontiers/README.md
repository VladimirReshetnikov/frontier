# Fourier valleys, moment twins, and fractional energy

## New results for the Fabius–Rvachev function

Research continuation for Vladimir Reshetnikov, 14 December 2026.

The complete paper is `fabius_fourier_frontiers.pdf`. Its self-contained LaTeX source is
`fabius_fourier_frontiers.tex`; the only external assets it needs are the three PDF
figures in `figures/`. The bibliography is embedded in the TeX source.

## Main results

1. A sharp stretched-exponential lower-tail law for the dyadic log-sine cocycle,
   with conditional longest-run geometry, valid above `(n log n)^(2/3)` and below
   `n^2`. At scale `c n^2`, a separate piecewise rate and its conditional geometry
   are proved.
2. The resulting explicit spectrum for the frequency of exceptionally small
   Fourier values on dyadic shells.
3. Exact quadrature at every phase, yielding an affine, total-variation isometric
   embedding of arbitrary phase laws into the same indeterminate moment class.
   Bounded null modes and a continuous Mellin-harmonic construction are explicit.
4. A singular continuous, full-support limit for rescaled derivative-frequency
   energy, realized by the classical Thue–Morse measure. Its characteristic
   functions have an eventually exact correction on each compact interval.
5. An all-orders fractional-energy expansion with a nonconstant periodic leading
   profile, an antiperiodic first correction, an explicit remainder estimate, and
   a positive integral that determines the correction's sign and real zeros.
6. An exact flat separation between two characteristic functions with identical
   jets, together with its small-Fabius logarithmic scale.

Section 1 and the source/dependency appendix distinguish inherited results,
classical methods, extensions, and questions left open. No Lean formalization or
exhaustive claim of priority is made. The central results are analytic theorems;
the numerical files are supporting checks.

## Build the paper

From this directory, with a recent TeX installation:

```sh
latexmk -pdf fabius_fourier_frontiers.tex
```

Alternatively, using Tectonic (the compiler used for the supplied PDF):

```sh
tectonic fabius_fourier_frontiers.tex
```

The source uses standard packages including `amsmath`, `amsthm`, `mathtools`,
`lmodern`, `microtype`, `geometry`, `graphicx`, `booktabs`, `longtable`, `tabularx`,
`enumitem`, `fancyhdr`, `titlesec`, `xurl`, `hyperref`, and `cleveref`.

## Reproduce the computations

Python 3.12 was used. Install the versions in `requirements.txt`, then run:

```sh
python verify_probability.py
python verify_spectral.py
python evaluate_positive_B.py --dps 40 --output positive_B_values.json
```

`verify_probability.py` uses only Python's standard library. It checks 11,475
incomplete-run identities, 80 centering identities, 49,140 binary-word/horizon
cases, and 10,000 merging identities by exact arithmetic.

`verify_spectral.py` checks 8,204 finite-correlation identities, 16,395 coefficient
bounds, and 1,024 generating-product coefficients exactly. It also evaluates
all-phase quadrature, compares Fourier and positive-integral evaluations of the
fractional profiles, checks resolution and spatial truncation, and regenerates
the figures and `fractional_profiles.csv`. The spatial periodization and CDF
calculations may take several minutes and use hundreds of megabytes of memory.

`evaluate_positive_B.py` independently evaluates the positive integral with
`mpmath`, using a half-grid Parseval computation of the normalization. It reports
analytic bounds for omitted terms in that normalization. Its quadrature and
rounding are not interval certified. Increase `--dps` for a precision comparison.

The stored `probability_verification.txt`, `spectral_verification.json`,
`spectral_verification.txt`, and `positive_B_values.json` record the checks used
for this version. Floating-point plots and decimal tables are illustrations and
cross-checks, not proofs of asymptotic claims or of singularity.

## Files

- `fabius_fourier_frontiers.tex`, `fabius_fourier_frontiers.pdf`: complete paper.
- `figures/`: publication-ready vector figures.
- `verify_probability.py`, `verify_spectral.py`: exact checks and illustrations.
- `evaluate_positive_B.py`: independent positive-integral computation.
- `*_verification.*`, `positive_B_values.json`, `fractional_profiles.csv`: results.
- `SOURCE_MANIFEST.md`: inspected source versions and attachment digests.
- `SHA256SUMS`: digests of the files in this archive other than the digest file.

The original attached and repository manuscripts are not duplicated in this
archive. The new paper contains the definitions and proofs needed to read it
independently, and the manifest identifies the source material precisely.
