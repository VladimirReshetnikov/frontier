# Superlinear block complexity and repeated factors in the digits of pi

Research manuscript prepared for Vladimir Reshetnikov, 13 December 2026.

## Result and status

For every fixed integer base b >= 2 the paper derives

    p_b(n)/n -> infinity,  R_b(n)/n -> infinity,  ell_b(N)/N -> 0.

Here p counts distinct length-n blocks, R is the zero-based second starting
index of the first repeated block, and ell is the longest repeated substring
within the first N digits, allowing overlap.

These infinite results are proved from the **recent curve-period Subspace
Theorem**. The exact source and verification boundary are recorded in the
paper and SOURCE_AUDIT.md. We inspected its source and reported independent
verification; we did not rebuild the upstream proof. Our new deductions
have not been formalized in Lean.

**Normality, simple normality, and occurrence of every prescribed word in pi
are not proved.** The paper also constructs nonnormal numbers satisfying all
the extracted sparse-multiplier bounds, simultaneously in every base.

## Contents

- `pi_block_complexity.pdf`: complete paper with proofs and references.
- `pi_block_complexity.tex`: standalone LaTeX source.
- `SOURCE_AUDIT.md`: pinned sources and exact dependency boundary.
- `code/certified_digits.py`: integer BBP digit certificate and statistics.
- `code/check_combinatorics.py`: exhaustive finite-word and machine checks.
- `code/check_bbp.py`: exact symbolic and rational BBP correction checks.
- `checks/`: recorded outputs and the certified hexadecimal prefix.
- `build.sh`: paper build helper.
- `SHA256SUMS`: file hashes, excluding the manifest itself.

## Additional deductions

The proof treats bounded signed sparse sums of base powers, including
cancellation. It gives exponent-one approximation bounds for bounded-sparse
and bounded-run denominators, orbit separation, Hamming separation of early
blocks, and exclusion of index automata in every input base.

For every finite word, a time-independent predictor with S states and E
errors satisfies

    S >= N - (E+1)*(ell(N)+1) + 1.

Consequently a fixed error budget requires N-o(N) states for pi, using the
new input. This counts states, not bits of space. A separate extension of
the attached paper gives an explicit error bound for every sublinear state
budget, using that paper's exceptional-scale theorem.

Explicit rational BBP corrections of order L give Fourier-sum transfer
error `O_L(|h|^(1/(L+2)))` and interval-discrepancy transfer error
`O_L(N^(-(L+2)/(L+3)))`. They do not establish cancellation in the sums.

## Reproduce the finite checks

Run Python 3.10 or later without `-O`, from this directory:

```sh
python3 code/certified_digits.py
python3 code/check_combinatorics.py
python3 code/check_bbp.py
```

The first two programs use only the standard library. The third uses SymPy
(version 1.14.0 in the recorded run). All pass/fail decisions use exact
arithmetic. Decimal approximations in its log are descriptive only.

The certificate contains 8,192 hexadecimal fractional digits, or 32,768
binary digits. The longest repeated binary substring has length 30.
A predictor making at most 100 errors on this finite prefix needs at least
29,638 states. This finite statement uses neither the recent Subspace
Theorem nor the supplied exceptional-scale theorem. Finite computations do
not verify asymptotic claims or imply normality.

## Build the paper

```sh
bash build.sh
```

The helper uses Tectonic, otherwise latexmk, otherwise two pdflatex runs.
Standard AMS, Latin Modern, microtype, hyperref, titlesec, fancyhdr, enumitem,
booktabs, xurl, and TikZ packages are needed. No external figures or
bibliography processor are required.

## Attribution

The proof follows the Subspace Theorem strategy of Adamczewski and Bugeaud,
using the new coefficient-field theorem from the December 2026 OpenAI math
release. The quantitative prediction extension builds on the user-supplied
paper. The BBP and recurrence/orbit sources are credited in the bibliography.
No claim of publication priority or independent formal verification is made.
