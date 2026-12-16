# Sparse multipliers and block complexity of pi

Research manuscript prepared for Vladimir Reshetnikov, 13 December 2026.

## Main result and its dependency

The paper proves, from the explicitly stated curve-period Subspace Theorem supplied in OpenAI's December 12 release, that for every fixed integer base b >= 2:

- The first second-start position R_b(n) of a repeated n-digit word satisfies R_b(n)/n -> infinity.
- The total factor complexity p_b(n) satisfies p_b(n)/n -> infinity.
- For each fixed D and C, all n-digit words starting within the first Cn positions of pi, pi^2, ..., pi^D are eventually pairwise distinct, apart from identical expansion/position comparisons.

The main arithmetic theorem is more general: if 1, alpha_1, ..., alpha_d are rationally independent real elements of the curve-period field and each q_i is a sum of a fixed bounded number of bounded integer multiples of powers of b, then the distance of sum(alpha_i q_i) to an integer exceeds H^(-epsilon), for every fixed epsilon > 0 and all sufficiently large H = max |q_i|.

These are deductions from an imported theorem, not a fresh verification of its full Lean development. The exact statement, pinned source, proof wrapper, selected dependencies, and field membership were inspected. No full upstream kernel build was performed. See UPSTREAM.md and source_manifest.json for the precise scope.

## What the BBP section establishes

This part is independent of the imported period theorem. It proves sharp explicit upper and lower bounds for the BBP tail, and a finite inequality bounding digit-block total variation by close-pair counts for the exact rational BBP recurrence.

For k = floor(c log_16 N), 0 < c <= 1, an upper bound B_N(k) <= N^(2-c+o(1)) would imply binary and hexadecimal normality; dyadic N suffice. This asymptotic pair-count bound is NOT proved in this manuscript. Counterexamples show why early nonrepetition and all asymptotic coefficients of the forcing are insufficient to deduce normality.

No proof of normality, simple normality, or limiting digit frequencies for pi is claimed. No global novelty or priority claim is made for established methods or the automaticity corollary.

## Files

| File | Contents |
| --- | --- |
| pi_sparse_blocks.pdf | Complete typeset paper. |
| pi_sparse_blocks.tex | Standalone LaTeX source, with the BBP sections and numerical table included inline. |
| verify.py | Standard-library-only exact digit certification, BBP polynomial/tail checks, and substring statistics. |
| digit_certificate.json | Exact rational enclosure of pi, digit certification metadata, and hashes of the digit files. |
| results.json | Finite statistics with witnessing offsets/words and check counts. |
| stats_table.tex | Regenerable LaTeX table of the finite statistics; already included inline in the paper. |
| digits/ | Certified binary and hexadecimal prefixes of pi and pi squared. |
| UPSTREAM.md | Explanation of the imported input, provenance, and verification limits. |
| source_manifest.json | Machine-readable pinned source identities and related references. |
| Makefile | Convenience build and verification commands. |
| SHA256SUMS | Checksums of all other files in this archive. |

## Reproduce the exact computations

Use Python 3.10 or later, without optimization mode:

```sh
python3 verify.py
```

The script uses only the Python standard library. It encloses Machin's formula with integer arithmetic, certifies 65,536 fractional binary digits of both constants, checks the suffix-array calculation against 5,569 exhaustive small-word pairs, and verifies the BBP identities and both tail bounds at 129 positions. It overwrites the generated data and table; elapsed-time fields can vary. The static table embedded in the paper corresponds to the default parameters.

The computed digits and finite statistics are illustrations. They do not prove the asymptotic statements or supply a convergence rate.

## Compile the paper

With Tectonic:

```sh
tectonic -X compile pi_sparse_blocks.tex
```

With a standard LaTeX installation:

```sh
pdflatex -interaction=nonstopmode -halt-on-error pi_sparse_blocks.tex
pdflatex -interaction=nonstopmode -halt-on-error pi_sparse_blocks.tex
```

The source is self-contained and needs no external images or bibliography processor. It uses standard packages listed in its preamble. The distributed PDF was compiled with Tectonic and visually inspected.

## Attribution

The method follows classical Subspace-Theorem digit-complexity arguments of Adamczewski and Bugeaud and related work. The paper cites Yu's recent finite-prime result and Krisman's contemporaneous application of the same period input, which already notes nonautomaticity. Exact bibliography and source links are in the paper and provenance files. No third-party source trees or manuscript PDFs are bundled.
