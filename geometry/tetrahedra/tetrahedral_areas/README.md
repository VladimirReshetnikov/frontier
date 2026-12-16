# Projected areas and the volume of enclosing tetrahedra

For a convex body K in three dimensions let m(K) be the least volume of a tetrahedron containing K. The paper proves

    9/2 ≤ sup_K m(K)/vol(K) ≤ 2700/467 = 5.781584582441114…

The previous upper bound in the supplied report *Tilted contact planes for enclosing tetrahedra* is 2700000/464233 = 5.81604496018… . The general theorem is computer-assisted. The proof uses extra area in six planar projections to bound a mixed-volume increment. It does not assume a numerical conclusion from either supplied report.

For centrally symmetric bodies the upper bound is 9/(1+2q) = 5.55136181267… where q is the root in (0,1) of (6+4q−q²)³ = 216(2−q). The proof of this bound in Sections 2–6 needs no exhaustive computation. The exact supremum remains open.

## Files

The PDF is the 18-page paper. Its LaTeX source contains the figure and bibliography. The verification folder contains the C++ verifier, shell scripts, an independent Python diagnostic and reference outputs. No external data files or network services are required. The proof has not been formalized in a proof assistant.

## Build the paper

With a standard TeX Live installation including Latin Modern, TikZ, microtype, titlesec and fancyhdr, run twice from the extracted folder.

    pdflatex -halt-on-error -interaction=nonstopmode tetrahedral_areas.tex
    pdflatex -halt-on-error -interaction=nonstopmode tetrahedral_areas.tex

## Reproduce the computer-assisted proof

Run from the extracted folder on a system with GNU C++17, OpenMP, signed 128-bit integers and the sanitizers in the build scripts. The reference environment used g++ 14.2 on x86-64. The argument 8 gives the thread count. Both passes must print PASS. Do not disable assertions or sanitizer checks.

    cd verification
    sh run.sh 8

The first pass proves the preliminary estimate F ≥ (9/2)s. The second proves the volume estimate vol(K)/vol(P) ≥ 467/100. The reference output is in run.txt. Floating-point arithmetic proposes multipliers, root seeds and partitions. Box exclusions are checked with integers. Counts can vary with the proposals.

The additional run repeats both passes with 36 fractional bits in place of 32, a different depth for distributing subtrees and a different compiler optimization level. See precision.txt. It tests the same proof and algorithms.

    sh precision.sh 8

The main run took about six minutes with eight threads in the reference environment. The finer repeat took about seven minutes. The source verify.cpp adapts the arithmetic, traversal, exterior inequalities and multiplier search from the tilted contact report. The new local argument is in area.hpp. Appendix A includes a map of the routines.

## Independent finite diagnostics

From verification, with Python 3.10 or newer and the standard library, run

    python3 checks.py

The expected output is in checks.txt. The diagnostic checks the constants, the lower-chain and support-jump formulas for 512 rational projections, all 41,472 ordered choices of witnesses on those inputs, five truncations and 96 rational contact frames. It does not replace the exhaustive proof.

## Integrity

From the top of the extracted folder run

    sha256sum -c SHA256SUMS
