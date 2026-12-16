# The Complexity of Exact Computation with Precomputed Summaries

**Sharp input-mass bounds, nonlinear preprocessing, and almost square-root logarithmic speedups**

[Topic](../README.md) · [Paper](summary_complexity.pdf) · [LaTeX source](summary_complexity.tex)

## Main result

Partition E inputs into H nonempty groups and apply an admissible batch of
Fourier transforms, all of common order m >= 2, to the group sums. If E_b is
the total size of the groups other than the b largest, the optimal online
binary linear-gate complexity with b precomputed scalar summaries is bounded by

```
c (E_b + H sqrt(log m))
    <= online cost
    <= C_epsilon (E_b + H (log m)^(1/2+epsilon)),
```

for b at most a sufficiently small fixed fraction of H. The bounds hold for
every group-size profile. The upper algorithm stores the largest group sums.
The lower bound permits arbitrary overlapping linear summaries, arbitrary
formal rational summaries and binary rational gates, and arbitrary C1 summaries
and binary C1 gates over the reals on a nonempty open set. The main external
input is the robust batched Fourier theorem identified in the paper.

A fixed 2-by-32 tensor kernel gives an explicit family with:

- Fresh-input optimal complexity **Theta(N)**.
- Preprocessed optimal online complexity **N/(log N)^(1/6+o(1))**.
- Output dimension H = Theta(N/(log N)^(2/3)).
- A cache of b = N/(log N)^(0.6715082342575552...+o(1)) scalars, which is o(H).

More generally, every fixed logarithmic saving exponent strictly below 1/2 is
obtained by a suitable fixed kernel. These are exact circuit-complexity results
on explicitly specified dimension sequences. The positive epsilon in the
Fourier upper bound remains; the endpoint upper bound is not asserted.

The paper also proves a complementary robustness theorem for uniformly dense
column matroids, and a rectangular tensor classification relative to the prior
ProveIt invertible-tensor theorem. The latter appendix is not needed for the
main summary results.

## Important accounting and verification boundaries

Preprocessing is measured separately. For the supplied group sums, preparing
the cache and computing the remaining groups once uses exactly E-H additions
in total. A point increment needs at most one additional cache addition when
fixed routing metadata is available. The gain concerns the online phase when
summaries are already supplied or maintained.

The circuit model has arbitrary field constants, binary gates, free routing,
and zero or scaled single-wire output readouts. The results do not assert a
bit-operation, stability, or unrestricted word-RAM bound. The rational result
requires formal identities, including over finite fields. No proof-assistant
formalization of the new results is supplied.

The reference code uses the **classical Walsh butterfly**, exactly H*t gates
for H/2^t blocks of order 2^t. It checks the grouping, caching, tensor identities,
integer certificates, and complexity accounting. It does not implement or
independently verify the imported H*t^(1/2+epsilon) circuit.

## Contents

| Path | Purpose |
| --- | --- |
| `summary_complexity.pdf` | Complete paper, including proofs and bibliography |
| `summary_complexity.tex` | Complete LaTeX source; bibliography is embedded |
| `figures/` | Vector PDF figures, PNG previews, and exact/formula data |
| `make_figures.py` | Regenerates the analytic figures; these are not runtime benchmarks |
| `code/summary_transforms.py` | Exact reference transforms, cache maintenance, and algebraic utilities |
| `code/verify.py` | Deterministic finite verification suite |
| `code/verify_exponents.py` | Exact integer certificates for the explicit exponent choices |
| `code/README.md` | Reference API, cost conventions, and test scope |
| `verification/reference_checks.json` | Successful full reference check record |
| `verification/exponent_checks.json` | Exact exponent-certificate results |
| `verification/proof_audit.md` | Internal mathematical review and edge-case record |
| `verification/pdf_audit.json` | Build/layout checks for the delivered PDF |
| `verification/build.log` | Final successful TeX build output |
| `provenance/sources.md` | Exact source statements and attribution boundary |
| `provenance/novelty_screen.md` | Scope and outcome of the prior-art check |
| `provenance/source_manifest.json` | Pinned commits, blobs, and local source/attachment hashes |
| `build.py`, `Makefile` | Rebuild helpers |
| `SHA256SUMS` | Checksums for the delivered package files |

## Rebuild the paper

The vector figure PDFs are included, so rebuilding the paper does not require
Python plotting dependencies. Use one of:

```sh
python build.py
```

```sh
tectonic --keep-logs --keep-intermediates summary_complexity.tex
```

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error summary_complexity.tex
```

`build.py` prefers Tectonic, then a configured `latexmk`, then `pdflatex`.
It writes the compiler output to `verification/build.log` and reports failure
if the compiler fails. A normal LaTeX installation needs the standard packages
listed in the source. This delivered PDF was built with Tectonic/XeTeX.

To regenerate both plots, install Matplotlib and run:

```sh
python make_figures.py
```

## Run the verification

The checks require Python 3.10 or later and no third-party packages:

```sh
python code/verify.py --json verification/reference_checks.json
python code/verify_exponents.py > verification/exponent_checks.json
```

`make check` runs both commands. All random-looking examples use fixed seeds.
The reports record counts, fields, integer inequalities, and the backend scope.
The delivered suite passed, including all F3 subspaces through dimension four,
70,374 weighted subspace-cover comparisons, 1,275 point updates, and the balanced
tensor checks. Finite checks support the implementation and derivation; the
asymptotic conclusions rest on the written proofs and cited theorem inputs.

## Reading guide

For the principal result, read Sections 1–4. Section 5 derives the exact cache
profile; Section 6 gives the explicit exponent separations. Section 7 accounts
for preparation and point updates. Section 8 explains when column geometry
prevents the speedup. Sections 9–10 state verification limits and further
questions. Appendix A treats rectangular tensors; Appendix B summarizes the
proof dependencies.

The paper distinguishes proved deductions from imported results and records
the finite scope of the novelty search. It does not claim an exhaustive global
priority check or external peer review.
