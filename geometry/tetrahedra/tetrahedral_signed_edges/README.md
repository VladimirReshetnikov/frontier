# Signed edge weights and the volume of enclosing tetrahedra

For positive-volume compact convex bodies K in three dimensions, write m(K) for the least volume of an enclosing tetrahedron. The paper proves

    9/2 ≤ sup_K m(K) / vol(K) < 450/71 = 6.3380281690…

The supplied maximum-simplex paper gave 300/47. The stated upper endpoint decreases by 150/3337, or about 2.39% of the earlier interval width. The exact supremum remains open here.

## What to read

The 16-page PDF and its single-file LaTeX source are in this directory. Sections 2–5 reduce the theorem to Lemma 7. Section 6 proves the lemma using seven groups of finite inequalities, specified in the appendices. Section 7 gives two rational examples. The second example limits the unchanged matrix comparison. No geometric realization is asserted for either matrix.

## Reproduce the proof

From the directory containing this file, use Python 3.10 or later with assertions enabled and the standard library including lzma. No network access, solver, earlier proof archive or third-party packages are needed.

```sh
python3 verify.py 4
python3 audit.py 4
python3 examples.py
```

The optional positive integer is the worker count. Run all three programs to successful completion and check the PASS lines. The expected outputs are in verification.txt, audit.txt and examples.txt.

- verify.py checks the scalar bounds, 1,608 comparisons for the lines, all 434 initial bounds and all 693,426 leaves of the proof trees. It checks band coverage, all splits, multiplier signs, arithmetic bounds and margins. Its decisions use exact integer or rational arithmetic.
- audit.py independently replays the 693,860 affine witnesses. It obtains the tree sum by a determinant expansion and the edge expressions by Laurent expansion. It uses a separate method for exponentials, chord slopes, and tree traversal. It relies on verify.py for the scalar comparisons.
- examples.py checks the examples with rational arithmetic and integer bounds on cube roots. Floats are used only for displaying the results.
- proof/ contains 31 XZ-compressed text files. The first digit indicates the group and the second the band, numbered from zero. All proof data are included here.

The programs cover the finite steps. The geometric reductions and their connection to the finite tests are proved in the paper. The result is computer-assisted and has no proof-assistant formalization in this archive.

For a byte-integrity check on systems with GNU coreutils, run `sha256sum -c SHA256SUMS` before rebuilding anything.

## Build the paper

Use a TeX Live installation with pdfLaTeX, Latin Modern, AMS packages, mathtools, microtype, geometry, xcolor, TikZ, booktabs, titlesec, fancyhdr and hyperref. The drawing and bibliography are embedded.

```sh
pdflatex -halt-on-error tetrahedral_signed_edges.tex
pdflatex -halt-on-error tetrahedral_signed_edges.tex
```

Rebuilding may change the PDF metadata.

## Optional numerical search

The search and checking programs adapt the ones supplied with *A maximal inscribed simplex and the volume of enclosing tetrahedra*. All proof files were computed for the new inequalities. To generate fresh candidates, use NumPy, SciPy, and GNU g++ with C++17 support, on Linux. The output directory must be new.

```sh
python3 search/generate.py ../regenerated
python3 ../regenerated/verify.py 4
python3 ../regenerated/audit.py 4
```

For a short trial, append band names, for instance `python3 search/generate.py ../trial 30 40 71`. A partial set deliberately fails the full coverage check. Search uses floating point and may vary with compiler and hardware. It has no role in the validity of the exact verification. The generator passes a convex model to solve.cpp and uses round.cpp to reduce witness precision while retaining a positive margin.
