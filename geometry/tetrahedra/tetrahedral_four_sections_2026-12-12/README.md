# Four sections of a convex body and its least enclosing tetrahedron

The PDF and the single LaTeX source contain the paper. The verification directory contains the programs and the numerical records. The four-dimensional and five-dimensional calculations are independent. The proofs of the reductions are in the paper.

The unrestricted upper bound is 1800/341. A universal bound below five remains unresolved. Theorem 2 gives 1350/271 when a minimum enclosing tetrahedron and the tight enclosure with opposite outward normals have equal volume. The table on page 16 lists the hypotheses for the other bounds. Section 9 distinguishes a limitation of the scalar inequalities from a geometric example. Sections 10 and 11 use both sets of coordinates. Section 7 gives the analytic estimate for a large opposite enclosure.

## Build

Use a TeX Live installation with pdfLaTeX, Latin Modern, AMS-LaTeX, mathtools, microtype, geometry, booktabs, fancyhdr, titlesec, TikZ and hyperref. The drawings and references are included in the source.

```sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_four_sections.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_four_sections.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_four_sections.tex
```

## Verify

The scripts use a Linux shell, GNU C++17 with signed 128-bit integers and the sanitizer runtime, OpenMP for the large computation and Python 3.10 or later with its standard library. Keep all assertions and overflow checks enabled. No solver or network connection is required. All numerical thresholds are rational.

```sh
cd verification
python3 paired.py
sh sections.sh
python3 areas.py
sh run.sh 8 32
sh run.sh 9 34
```

* The two-coordinate argument uses paired.py, paired.txt and the planar cost function from audit.py. The table specifies subdivisions and weights. All inequalities are recomputed with rational arithmetic. The calculation checks 85 unconstrained leaves and 66 leaves with six cases each. See paired_log.txt.
* The area test uses sections.cpp followed by a separate exact replay in audit.py. The temporary file passes only split and weight choices between the programs. The run checks 7,068 leaves. See sections.txt.
* The optional example program areas.py computes the missing areas and the endpoint cost for a polytope. With no arguments it tests two examples. The output is in areas.txt. An optional file argument takes four nonnegative rational coordinates summing to three per line. The program assumes that the supplied frame is minimum when reporting the sufficient test. It does not establish minimality.
* For the unrestricted estimate, run.sh compiles verify.cpp with direct.hpp. The first argument selects the thread count. The second selects the number of fractional bits. Each run first verifies the preliminary bound and then verifies the final bound. These traversals take substantially longer than the planar checks. Reference outputs are general.txt and general34.txt. Each precision rounds 1023/200 up separately. The two runs use the same algorithm. The 32-bit fractional calculation alone suffices.
* The programs certify the finite inequalities subject to the translations of the geometric proofs into code. No proof assistant is required or used.

To check the extracted files before rebuilding, run `sha256sum -c SHA256SUMS` from this directory. Rebuilding the PDF may change its timestamp and checksum.
