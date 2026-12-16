# Cycles of supporting planes and the volume of enclosing tetrahedra

Theorem 1 concerns the least volume of a tetrahedron containing a three-dimensional convex body, divided by the volume of the body. The upper bounds are 300/61 for centrally symmetric bodies and 16/3 for arbitrary bodies. The cube gives 9/2 as a lower bound. Sharpness remains open.

## Reading and building the paper

The PDF and its self-contained LaTeX source are included. Sections 3–5 derive the common projection estimates. Sections 6–8 prove the symmetric result, and Sections 9–13 prove the general result. Sections 14–16 discuss the limits of these tests, a related section inequality and the ProveIt catalog. The appendices give the arithmetic and reproduction instructions.

Run the following command three times from the extracted project directory to rebuild the paper with a standard TeX Live installation. Figures are drawn in TikZ and the bibliography is inline.

```sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_cycles.tex
```

To check the files as distributed, run this before rebuilding.

```sh
sha256sum -c SHA256SUMS
```

## Reproducing the computer-assisted proof

The reference environment used x86-64 Linux, GCC 14.2, GNU C++17 including signed 128-bit arithmetic, OpenMP, the GCC sanitizer runtime, a POSIX shell and Python 3. The Python checks use only the standard library. The verification requires no external data or network access. Keep assertions and the diagnostic flags enabled. Do not use fast-math.

```sh
cd verification
sh check.sh 3
```

The thread count controls the general calculation. The symmetric program uses one thread. Progress goes to standard error. Both C++ programs build in temporary directories. The general covering is the longest stage. A full run should finish successfully and print four PASS lines in total, one for the symmetric calculation, two for the general calculation and one for the examples. A timeout, sanitizer diagnostic or unresolved box does not count as success. The three coverings are checked during execution. The saved counts are for comparison only.

| Calculation | Reference output | Terminal boxes |
| --- | --- | ---: |
| Symmetric, 34 fractional bits | symmetric.txt | 312,712 |
| General, first pass | general.txt | 59,839 |
| General, second pass | general.txt | 2,242,782 |
| Supplementary symmetric, 32 fractional bits | symmetric32.txt | 312,838 |

In the symmetric records row 0 counts bisections. Rows 1 through 8 give the terminal categories in the order of the table in Section 8. Floating-point proposals can change the counts. Certification uses integer checks with the rounding bounds in Appendices A and B. The work has not been formalized in a proof assistant.

To repeat the full check using the supplementary symmetric grid, run `SECOND_GRID=1 sh check.sh 3` from the verification directory. This changes only the symmetric compilation. To rerun only the two general passes in order, use `sh run.sh 3`. To check the small rational examples separately, run `python3 examples.py`. The expected output is in examples.txt.

## Source guide

- symmetric.cpp checks the row inequalities, exposed coordinates and directed cycles.
- verify.cpp runs the shape coverings and the scale division. The second pass depends on the first.
- direct.hpp checks the seven-dimensional quadratic forms for the projection estimates.
- examples.py checks selected scalar comparisons, both geometric obstructions and the identity-shape matrix example. It does not replace either covering.

The paper credits the two supplied manuscripts and the earlier verifier on which the general computation builds. All source and data needed for these results are included here.
