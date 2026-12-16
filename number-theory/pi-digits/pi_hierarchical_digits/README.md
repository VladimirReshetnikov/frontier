# Beyond digit changes

## Quantitative separation of π from binary substitution sequences

Research manuscript prepared for Vladimir Reshetnikov, 13 December 2026.

Read `pi_hierarchical_digits.pdf`. Its complete, self-contained source is
`pi_hierarchical_digits.tex`; no external section or figure files are needed
to compile it.

## Main conclusion

Fix an integer k ≥ 2 and 0 < α < 1. In every integer base b ≥ 2, the digits
of π in positions [ceil(N^α), N) disagree at least

    c_(α,k) (log N)^(3/2) / log log N

times with every sequence that, for each length k^j, can be partitioned
(after a freely chosen alignment phase) into at most two block values.
The constants and large-N threshold are uniform over the base and the
comparison sequence. This includes all digit codings and shifts of fixed
points of two-letter constant-length substitutions. The comparison class
does not include every binary-valued automatic sequence.

A simultaneous version holds for hπ with 1 ≤ h ≤ b^(N^γ), whenever
0 < γ < α. The proof supplies disjoint cells that work in common for all
these multipliers and all comparison sequences.

The paper extends the interpolation estimate in the supplied
`pi_digit_changes` manuscript by retaining the size of a prescribed
denominator factor. It combines the resulting exceptional-scale cover
with Yu's fifteen-block identity and a count of disjoint tests. It also
contains a restricted optimality result for that finite certificate,
finite-state prediction consequences, an exact paired-XOR selection
theorem, a certified numerical example, and a non-normal family with
even stronger separation.

**Normality and simple normality of π are not proved.** Section 8 states
the remaining BBP Weyl-sum problem precisely. Section 9 proves that even
linear distance from the comparison class does not imply simple
normality. The exact paired-XOR result uses a newly chosen uniform seed;
it is not a source of fresh randomness from a deterministic digit string.

## Files

| File | Contents |
| --- | --- |
| `pi_hierarchical_digits.pdf` | The complete 29-page paper |
| `pi_hierarchical_digits.tex` | Standalone LaTeX source, including the geometric proof and finite certificates |
| `check_template_certificate.py` | Exhaustive integer and rational checks for the fifteen-block certificate and fourteen-block obstruction |
| `template_certificate_checks.json` | All recorded counts and 42 nonzero maximal-minor certificates |
| `check_pi_blocks.py` | Exact rational BBP digit certification and the eight-pair XOR example |
| `pi_block_example.json` | Certified digit hashes, block data, rank, and enumeration results |
| `pi_block_checks.txt` | Human-readable output from the π example |
| `example_table.tex` | The reproducible example table; already incorporated in the main source |
| `check_algebra.py` | Exact BBP rational identity and determinant-margin algebra |
| `algebra_checks.json` | Recorded algebra checks |
| `CHECKS.md` | Verification commands, outcomes, and their mathematical limits |
| `SOURCES.md` | Pinned source snapshots, attribution, and source hashes |
| `Makefile` | Optional commands for compilation and checks |
| `SHA256SUMS` | SHA-256 checksums of the packaged files |

## Reproduce the finite checks

Use Python 3.10 or later; the programs use only the standard library.
Run the following from this directory:

```bash
python3 check_template_certificate.py
python3 check_pi_blocks.py
python3 check_algebra.py
```

The template and algebra scripts print JSON. The π script recreates
`pi_block_example.json` and `example_table.tex` beside itself and prints
a readable summary. The exact outputs in the archive were reproduced
and compared with the saved reports.

## Compile the paper

Use a standard TeX Live installation with pdfLaTeX and the packages listed
in the preamble, including Latin Modern, AMS packages, microtype,
booktabs, longtable, fancyhdr, enumitem, xurl, listings, TikZ, hyperref,
and titlesec.

```bash
pdflatex -halt-on-error pi_hierarchical_digits.tex
pdflatex -halt-on-error pi_hierarchical_digits.tex
```

Alternatively, run `make pdf`. The PDF was compiled successfully, checked
for unresolved references and overfull boxes, and visually inspected.
Timestamps and implementation versions can change the PDF checksum on
recompilation even when its mathematical content is unchanged.

## Proof and verification status

This is a mathematical research manuscript with a written proof and exact
finite checks. It is not a new Lean formalization, and no fresh build or
kernel replay of the referenced repositories was performed. The geometric
input from the user-supplied manuscript is reproduced and attributed;
the main arithmetic extension, symbolic counting argument, BBP analysis,
and limitation construction received separate mathematical reviews.

The programs verify the stated finite assertions. They do not prove
the algebraic-geometric interpolation theorem, the analytic determinant
estimate, or the asymptotic conclusion by computation. No claim of
priority beyond the inspected sources is made.
