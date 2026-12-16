# A bound of 128/21 for the volume ratio of enclosing tetrahedra

The main result is a computer-assisted proof that a compact three-dimensional convex body with nonempty interior has a containing tetrahedron of volume at most 128/21 times its volume. The lower bound is 9/2. The sharp constant remains open.

## Reading the paper

The PDF and the self-contained LaTeX source have the same base name. The figures, tables and bibliography are embedded in the source. The two supplied manuscripts are credited in the references. No files from either archive are needed to rebuild the paper or run the verification.

- Sections 2 and 3 give the geometric normalization and mixed volume estimate.
- Proposition 3 in Section 4 proves the new inequality with a prescribed contact plane.
- Theorem 4 gives a hand proof of a factor strictly below six for symmetric contact matrices, in the pointwise sense stated there.
- Proposition 5 supplies an exact obstruction for the previous family of grouping inequalities.
- Sections 8 through 12 and Appendices A through D describe the computational proof, arithmetic estimates and checks.

## Rebuilding the paper

Run these commands from the extracted folder with a full TeX Live installation.

    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_contact_planes.tex
    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_contact_planes.tex

## Verifying the files

Before rebuilding, run this in the extracted folder on systems with GNU coreutils.

    sha256sum -c SHA256SUMS

## Full verification

In the verification directory, run

    sh run.sh 8 new_samples.txt > new_run.txt
    python3 replay.py new_samples.txt

The reference run used GNU C++ 14.2 on x86-64, IEEE 754 binary64 round to nearest, contraction disabled, OpenMP and eight threads. It completed in about ten minutes. The C++ program has no external solver dependency. Keep fast math off. The vector-width preference in run.sh targets x86-64. The first argument is the thread count and the optional second argument names a new output file for the sample. Existing files at that sample path will be replaced.

The C++ run must complete with PASS. Its reference output is in verification.txt. It visited 103,842,815 cells and closed 51,921,408 leaves. Of the 32,021,318 weighted leaves, 24,053,070 used at least one direct contact with a positive weight. The tree traversal checks the shape space exhaustively. The proof relies on the one-sided floating-point error estimates in the paper. It has not been formalized in a proof assistant.

## Smaller checks

In the verification directory, use Python 3.10 or later with assertions enabled. Only the standard library is needed.

    python3 exact.py
    python3 replay.py

The reference outputs are in exact.txt and replay.txt. The first program checks the numerical constants and the separating example using fractions. The second reconstructs subdivision paths and checks the recorded weighted certificates by rational arithmetic and integer root bounds. The archived samples.txt contains 217 leaves, including 158 with positive weight on a direct contact. This replay is a cross-check of the finite proof. It does not check every leaf. Parallel scheduling affects the selected sample. The program generates the entire subdivision afresh on each full run.

## Source credits

The starting points for verify.cpp and replay.py were the corresponding programs in the supplied manuscript *Enclosing tetrahedra, cube stability and cyclic symmetry*. That manuscript credits *Eliminating scale in the enclosing tetrahedron problem* and *Tangent-weighted stars and the bound 25/4 for enclosing tetrahedra*. The new implementation adds the direct contact inequalities, the two-sided control for signed coefficients, and the corresponding recording and replay logic. The target, run script and counts were updated. All transcripts and samples in this archive come from the new run.
