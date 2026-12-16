# Exact finite checks and verification scope

All three programs use the Python standard library and exact arithmetic.
The runs supplied in this archive completed successfully. The template
and algebra JSON outputs were reproduced and compared with their recorded
reports; the π example regenerated its report and table successfully.

## Fifteen-block and fourteen-block certificates

Run with Python 3.10 or later:

```bash
python check_template_certificate.py
```

The output is recorded in `template_certificate_checks.json`.

The script checks three finite assertions using integers and exact rational arithmetic:

1. The survivor counts for binary words of lengths 0 through 15 under Yu's six shift-polynomial families are
   `1, 2, 4, 6, 10, 14, 20, 20, 22, 24, 30, 24, 24, 16, 8, 0`.
2. Every one of the 32,768 binary words of length 15 has a certificate from the six families.
3. For the length-14 word `00100110100101`, all 42 relevant difference matrices have full column rank. The JSON records a nonzero integer maximal minor for each matrix, together with its degree, window start, omitted row, and determinant.

The third check proves that length 14 does not suffice for the specified class of rational shift identities with `P(1)=0` and `deg(P)+1` consecutive cancellation equations. It does not establish optimality among every possible number-theoretic argument.

These checks certify only the finite combinatorial and linear-algebra assertions. They do not certify the analytic, geometric, or asymptotic proof.

## The eight surviving length-14 words

```text
00100110100101
01011001011010
01011010011010
01011010011011
10100101100100
10100101100101
10100110100101
11011001011010
```

The polynomial families originate in Yin-Kai Yu, *Ridout's theorem for pi*, arXiv:2612.11441v1, Section 5.4. The maximal-minor optimality check is an additional verification supplied with the present manuscript.

## Certified π block example

```bash
python3 check_pi_blocks.py
```

This program sums the BBP series through index 1032 using exact
`Fraction` arithmetic. Its rational tail enclosure has the same floor
at both endpoints after scaling the fractional part by 2^4096, certifying
the first 4096 binary fractional digits.

The SHA-256 of those 4096 ASCII digits, without a trailing newline, is

```text
df8a83f94069b1b23db284cc4f577635b7b338b37f73d44332adec8f7c2b465b
```

There are 4025 length-eight windows at zero-based starts 64 through 4088.
The minimum number outside an affine hyperplane of F₂⁸ is 1932, which
exceeds the sufficient nonoverlap threshold 225. The selected pairs have
starts

```text
(64,72), (80,88), (96,104), (112,120),
(128,136), (144,152), (160,168), (176,187).
```

The sixteen digit intervals are disjoint. Their eight pair differences
have rank eight, and all 256 choices of one word per pair give all 256
eight-bit XOR outputs exactly once. The JSON records the blocks,
certificate, and additional hashes. This finite example does not prove
normality or the asymptotic selection theorem.

## Exact algebraic identities

```bash
python3 check_algebra.py
```

The program verifies the positive rational form of the BBP coefficient,
the quadratic margin identity, and the exact polynomial reduction of the
determinant margin. It proves the stated rational lower bound for that
polynomial on its whole parameter interval by checking its coefficients
and a rational endpoint bound. The additional 65 exact rational samples
are supplementary sign checks, not a substitute for the full-range
inequalities in the manuscript. Output: `algebra_checks.json`.

## What was checked in the written proof

Separate reviews examined the geometric interpolation input, the new
denominator-profile determinant, the disjoint-cell argument, the paired
selection lemma, the BBP transfer, and the biased Bernoulli limitation.
The reviewed concerns were addressed in the final source, including the
integer scale domain, the triangular packet-coordinate argument for
logarithm truncation, and the deletion budget in the nonoverlap result.

These reviews are mathematical checks of a manuscript, not external peer
review or formal proof certification. The upstream Lean projects were
inspected at the source level; no new kernel replay was performed.
