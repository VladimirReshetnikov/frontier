# Tilted contact planes for enclosing tetrahedra

For a convex body K with interior in three dimensions, let m(K) be the minimum volume of a tetrahedron containing it. Theorem 1 proves

    9/2 ≤ sup_K m(K)/vol(K) ≤ 2700000/464233 = 5.816044960181633…

The supplied report *An upper bound below six for enclosing tetrahedra* gives 1125/188 = 5.98404255319… . The improvement removes about 11.32% of the gap from that upper bound to the cube lower bound. The sharp constant remains open.

The general result is computer-assisted. Proposition 9 proves an analytic bound for centrally symmetric bodies, the positive root of 32 x³ = 81 (x+3)². Neither proof has been formalized in a proof assistant.

## Reading the paper

- Sections 2–5 give the geometric preliminaries from the supplied report and identify the additional contact normals.
- Sections 6–9 prove the tilted inequalities, derive their regular model and control the skew part of the contact map.
- Sections 10–12 and Appendices A–C give the finite proof and its error analysis. It uses no previous numerical bound as an input.

## Files

The PDF and TeX have the same base name. The figure and bibliography are embedded in the TeX file. All calculations run locally. There are no downloaded certificates, solver dependencies or network inputs.

The verification directory contains the C++ traversal, build scripts, Python cross-check, an archived sample of main-pass boxes and the three reference outputs. The original report's affine arithmetic, partition code, multiplier search, traversal and sample replay have been adapted for this proof. The new tests and estimates are described in the paper.

## Rebuilding

Before rebuilding, the original files can be checked with GNU coreutils from this directory.

    sha256sum -c SHA256SUMS

To compile with TeX Live, run twice.

    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_tilts.tex
    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_tilts.tex

## Exhaustive proof

Run from the extracted directory using a fresh filename for the optional sample.

    cd verification
    sh run.sh 8 new_samples.txt
    python3 replay.py new_samples.txt

The 8 selects a thread count. Omit the sample argument to skip recording. Use GNU C++ with OpenMP, signed 128-bit integers and the sanitizers in the script. Keep assertions enabled. The reference build used GNU C++ 14.2 on x86-64. The main proof took approximately two minutes with eight threads.

The program performs two complete traversals. Pass (i) proves F ≥ 4.5 s. This justifies the estimate on the skew vector in pass (ii), which proves λF ≥ 4.64233. Both must print PASS. The reference counts are in verification.txt. Floating-point arithmetic proposes partitions, root seeds and weights. Only verified integer inequalities certify a box. Proposals and counts can vary by platform.

The optional additional check repeats both traversals on a finer grid. It uses the same proof and algorithms, with 36 fractional bits in place of 32, a different subdivision depth for parallel processing, and a different optimization level. See precision.txt.

    sh precision.sh 8

## Rational sample replay

Run from the verification directory with Python 3.10 or later, using the standard library and keeping assertions enabled.

    python3 replay.py

Without an argument it reads samples.txt. The 36 archived boxes have depths 26–69. Of these, 33 use the new tilted inequalities and 31 use the shape-dependent fourth weight array. The replay reconstructs the full box inequalities with exact rational arithmetic and rational root enclosures. It checks the subdivision paths and prefix condition. It also checks scalar constants from the paper. See replay.txt for the expected output. The sample alone cannot certify the global bound.

Each sample line contains the five grid center integers, the five grid half-widths, the bit mask for the four triangle savings, and twelve nonnegative integer multipliers. The first eight alternate direct and grouping tests for m = 0, 1, 2, 3. The last four correspond to the three matchings and the shape-dependent weights. The multiplier scale is immaterial. The Python implementation uses the grid of the main build for the input boxes and the rounded coefficient in Section 8.
