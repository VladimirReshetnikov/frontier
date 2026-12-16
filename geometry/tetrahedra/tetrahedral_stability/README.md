# Enclosing tetrahedra, cube stability and cyclic symmetry

For a convex body K in three dimensions let m(K) be the volume of a smallest containing tetrahedron. This paper studies the supremum of m(K)/vol(K).

The cube attains 9/2. The unrestricted upper bound proved here by computation is strictly below 619/100. Whether 9/2 suffices for all bodies remains open.

## Reading the results

- Sections 2–6 give an explicit linear stability estimate near the cube after affine normalization, together with a local theorem in every fixed dimension.
- Sections 7–9 express the enclosing volume as a minimum over two directions of a maximum over two sections. A nonagonal pyramid shows the obstruction to prescribing the first direction. A separate theorem gives 27/8 for a triangular projection and extends the estimate to projections between homothetic triangles.
- Sections 10–12 prove the sharp bound, including the equality condition, under independent coordinate sign changes and cyclic coordinate permutations up to an affine change of variables.
- Sections 13–17 and Appendix A explain the separate computer-assisted improvement from 6.20 to 6.19. This part uses the algorithm in the supplied report *Eliminating scale in the enclosing tetrahedron problem*, which builds on *Tangent-weighted stars and the bound 25/4 for enclosing tetrahedra*. The new computation uses a stronger threshold. The preceding geometric results are independent of the subdivision.

The LaTeX source contains the figures, tables and references. To rebuild the paper with a full TeX Live installation, run the following twice.

```
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_stability.tex
```

## Checking the archive

To check file integrity before making changes, run `sha256sum -c SHA256SUMS` in this directory. To check the mathematical constants and the recorded sample, use Python 3.10 or later with assertions enabled. Only the standard library is needed.

```
cd verification
python3 check_rationals.py
python3 replay.py samples.txt
```

The reference outputs are `rationals.txt` and `replay.txt`. The first script checks the local coefficient, Taylor bounds for the pyramid, the polynomial identities, all ten endpoint comparisons and the exact target. The second reconstructs paths from the root and checks a sample of weighted certificates using rational arithmetic. Each line of `samples.txt` contains a depth, a grouping count, the triangle vertices and the weighted grouping records. Binary fractions are written in hexadecimal. The sample is a cross-check only.

## Full verification

In a working copy of the verification directory run the following. This recompiles the program and **replaces samples.txt**.

```
sh run.sh 8 > new-run.txt
python3 replay.py samples.txt
```

The argument is the OpenMP thread count. The reference run took about 46 minutes with eight threads. Runtime depends on hardware. The reference environment was x86-64, GNU C++ 14.2, OpenMP and IEEE 754 binary64 round to nearest. Keep contraction disabled and avoid fast math. No external optimization libraries are required.

This run visited 433,906,773 cells and closed 216,953,387 terminal cells. The separate rational replay checked 3,903 sampled weighted cells. Compare standard output with `verification.txt`. The program checks coverage identities and prints PASS only upon completion. Progress goes to standard error. A search proposal that fails its margin check causes subdivision. Different schedules can select different sample cells, and changes in the compiler or processor can affect the search. The full argument relies on the C++ traversal and the one-sided roundoff estimates in the paper. The archive contains code to regenerate the tree, the totals and a sample of certificates. It contains no formal proof and does not store every leaf.

## Source credits

The supplied shape archive provided `verify.cpp`, `run.sh` and `replay.py`. The changes to the two programs consist of replacing the target with the binary fraction 4911033519345857 / 1125899906842624 and updating its comparison or description. The shell script is unchanged. All transcripts and sample data were generated afresh for this paper.
