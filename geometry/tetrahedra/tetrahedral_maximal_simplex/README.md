# A maximal inscribed simplex and the volume of enclosing tetrahedra

Research manuscript, 11 December 2026

For a three-dimensional convex body K write m(K) for its least enclosing tetrahedron volume. The universal supremum of m(K)/vol(K) lies in [9/2, 300/47]. The supplied Matching variance manuscript gave [9/2, 162/25]. The upper endpoint is smaller by 114/1175 and the interval is 4.90% narrower.

Theorem 1 uses a computer-assisted proof. Theorem 2 is an independent geometric result. In the class invariant under all signed coordinate permutations the sharp ratio is 9/2, with equality only for the cube. Whether this holds for all convex bodies remains open in this work.

## Reading the paper

The PDF and its self-contained LaTeX source are at the top level. Section 2 proves Theorem 2 and the lower bound. Sections 3–5 reduce the universal upper bound to Lemma 9. Sections 6–7 specify the finite proof and the witness format. Section 8 discusses what remains open. No earlier archive is needed.

## Checking the supplied proof

Use Python 3.10 or later with assertions enabled. Both programs require only the standard library, including lzma. In the extracted directory run

```sh
python3 verify.py 4
python3 audit.py 4
```

The optional integer specifies the number of worker processes. The first program checks all scalar bounds and the complete multivariable proof. The second rechecks the multivariable proof with a different determinant expansion, edge expansion, Taylor enclosure, chord calculation and traversal. The second program does not recheck the scalar bounds. Neither script formalizes the mathematical reductions. Both use integer or rational arithmetic for every verification decision.

The proof directory contains 12 XZ files named a0 through a9 for group 1 and b0 and b1 for group 4. The programs must exit successfully and report PASS. The primary log verification.txt has 464 line endpoint comparisons, 168 initial affine bounds and 449,771 leaves. The second log audit.txt counts the initial bounds and leaves together. These are exact coverage checks. The proof does not rely on sampling or numerical convergence.

To check integrity before rebuilding, use the following command with GNU coreutils.

```sh
sha256sum -c SHA256SUMS
```

## Building the PDF

Use a full TeX Live installation with pdfLaTeX, Latin Modern, the AMS packages and TikZ.

```sh
pdflatex -halt-on-error tetrahedral_maximal_simplex.tex
pdflatex -halt-on-error tetrahedral_maximal_simplex.tex
```

The figure and references are embedded. Rebuilding may change PDF metadata.

## Optional numerical search

The search directory is included for further research. Its programs are separate from verification. They use Python, NumPy, SciPy, and GNU g++ with C++17 support. From this directory, on Linux, the following creates a fresh directory next to the extracted one, then checks the generated candidates.

```sh
python3 search/generate.py ../regenerated
python3 ../regenerated/verify.py 4
python3 ../regenerated/audit.py 4
```

For a small experiment, pass band names after a fresh directory name, for example

```sh
python3 search/generate.py ../trial a0 b0 a2
```

This partial output does not cover the whole domain. The full checkers deliberately require complete coverage. In the supplied environment these three regenerated bands had the same uncompressed contents as the delivered ones.

The driver generates the lines and the convex programs. solve.cpp uses a primal-dual numerical search to find sites and multipliers, with subdivision by weighted chord errors. round.cpp selects a storage precision for each witness. The search uses floating point, so results may vary by compiler and CPU. A failed search is inconclusive. Accept a new certificate only after exact replay. Changing the target also requires updating and proving the corresponding scalar and geometric estimates.
