# Superlinear digit complexity of pi

Research manuscript for Vladimir Reshetnikov, 13 December 2026.

## Main result and its dependency

Taking the explicitly stated curve-period subspace theorem from the December 2026 OpenAI mathematics release as an input, this manuscript proves that, in every integer base b >= 2, the factor complexity of pi satisfies p_b(n)/n -> infinity. The paper gives a complete deduction from that input, including a signed sparse-denominator approximation theorem, a bound L_b(N) = o(N) for the longest repeated factor in a prefix, nonautomaticity, and finite-field digit-series transcendence. It also proves a joint separation theorem and a bound on common blocks of distinct positive integer powers of pi.

This is not a proof of simple or full normality. It does not show that every finite word occurs in pi, that each digit has a positive limiting frequency, or that the new qualitative limits have effective rates. The biased counterexample in the paper establishes the insufficiency of the scalar sparse estimates for normality. It does not assert the joint estimates for powers of its random variable.

The imported subspace theorem is specified in full in the paper and pinned in `source_audit.md`. Its published interface and selected source files were inspected. The complete upstream Lean build and comparator were not replayed. The new digital deductions are handwritten mathematical proofs, not newly machine-checked Lean theorems.

## Contents

- `pi_sparse_complexity.tex`: complete main LaTeX source, including bibliography.
- `pi_sparse_complexity.pdf`: compiled manuscript.
- `verify.py`: exact finite checks and certified digit computations, with optional plotting.
- `checks.json`: exact rational enclosure endpoints, digit certificates, finite measurements, and check results.
- `checks.txt`: readable verification output.
- `finite_data.tex`: generated tables included by the main source.
- `digits_base2.txt`, `digits_base10.txt`, `digits_base16.txt`: 4,096 certified fractional digits in each base.
- `figures/finite_prefixes.pdf` and `.png`: finite-data figure included by the main source.
- `source_audit.md`: exact imported theorem, provenance, inspected catalog paths, and limitations.
- `source_manifest.json`: commit-pinned source URLs and SHA-256 hashes of the inspected UTF-8 source bytes, plus attachment provenance.
- `SHA256SUMS`: checksums of the distributed files other than itself.

The input attachment and complete third-party repositories are not duplicated in this archive.

## Reproduce

Use Python 3.10 or later. Exact arithmetic and all finite checks use only the standard library.

```bash
python3 verify.py --no-plot
```

To reproduce the figure as well, install Matplotlib and run:

```bash
python3 verify.py
```

Compile the paper using a complete LaTeX installation:

```bash
latexmk -pdf -interaction=nonstopmode -halt-on-error pi_sparse_complexity.tex
```

Alternatively:

```bash
tectonic --keep-logs pi_sparse_complexity.tex
```

The supplied PDF was compiled with Tectonic. The main TEX file keeps the bibliography inline. The data table and PDF figure should remain alongside the source in their supplied paths.

## What the computations verify

The script certifies pi with the Machin identity and alternating arctangent bounds, using integer floor/ceiling arithmetic. It accepts a base-b prefix only when both rational endpoints yield the same integer after multiplication by b^4096. No floating-point agreement is used as certification.

The certificate uses scale 2^16512. Its interval width is 61044 scale units, less than 2^-16496 in real units. The first 4,096 digits in bases 2, 10, and 16 are each certified. The longest repeated factors in those prefixes have lengths 23, 6, and 6, respectively, with overlaps allowed.

Finite checks cover periodic rational approximants, the finite Hamming and state/error inequalities, suffix-array/LCP measurements, the cancellation of finite-place factors, and the positive BBP identity. These checks do not establish the upstream arithmetic theorem, the asymptotic limits, or normality. Full exact counts and their scopes appear in `checks.txt`.

## Relationship to the supplied manuscript

The earlier paper `pi_digit_changes(2).zip` already contains a quantitative digit-change lower bound of order (log N)^(3/2)/log log N, predictor bounds, and subset-averaging results. The present paper retains those as context rather than replacing them with a weaker change-count assertion. Its new conclusions concern factor complexity, recurrence, signed sparse denominators, and related finite-state restrictions, using the stronger curve-period coefficient theorem. No priority claim over other deductions from the recent release is made.
