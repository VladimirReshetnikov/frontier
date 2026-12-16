# An upper bound below six for enclosing tetrahedra

For a three-dimensional convex body K, let m(K) denote the least volume of a containing tetrahedron. This paper gives a computer-assisted proof that

    9/2 ≤ sup_K m(K)/vol(K) ≤ 1125/188 = 5.984042553191489...

The supplied paper *A bound of 128/21 for the volume ratio of enclosing tetrahedra* is the starting point. The new proof uses its mixed volume construction and a different choice of inscribed tetrahedron. No numerical conclusion or program output from the supplied paper is assumed.

## Reading the proof

- Sections 2–3 derive a determinant estimate for positive definite images of a rotated or reflected centroid simplex.
- Sections 4–6 reduce the three-dimensional problem to five shape variables and six nonnegative support excesses.
- Sections 7–8 give an analytic diagonal estimate and a formal limitation of the inequalities. The example is a set of numbers satisfying the inequalities. Its realization by a body is not claimed.
- Sections 9–12 and Appendix A give the finite proof and its integer arithmetic. Appendix B describes the checks.

The sharp constant remains open. The proof has not been formalized in a proof assistant.

## Rebuilding the paper

All figures and the bibliography are embedded in the TeX file. Run twice with a full TeX Live installation.

    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_reflections.tex
    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_reflections.tex

## Repeating the computation

In the extracted folder, verify the original files before rebuilding, using GNU coreutils if available.

    sha256sum -c SHA256SUMS

Run the following commands for the complete traversal and the optional sample replay. Supply a fresh name for the sample output.

    cd verification
    sh run.sh 8 new_samples.txt
    python3 replay.py new_samples.txt

The reference build used GNU C++ 14.2, x86-64, OpenMP and eight threads. The run took approximately two minutes. The first argument selects a thread count. With no second argument the program skips sample recording. Leave assertions and overflow checks enabled. An exhaustive run must end in PASS. The reference output is in verification.txt. Proposals may depend on the compiler or platform, so the precise counts can vary.

The C++ program regenerates the entire subdivision from its initial box. It does not load precomputed certificates. Floating point proposes partitions, initial cube roots and weights. The proof tests use integers with conservative error bounds. All 2,995,597 terminal boxes were excluded in the reference run. The linear programming routine that proposes weights was adapted from the supplied paper's verify.cpp.

## Smaller checks

In the verification directory run the following with Python 3.10 or later and assertions enabled. The standard library suffices.

    python3 replay.py

This checks the scalar and diagonal calculations and recomputes the inequalities on 42 archived weighted boxes with rational arithmetic. The sampled boxes have depths from 34 to 63. See replay.txt for the expected output. The sample provides a cross-check only. Use the C++ program to repeat the exhaustive proof.
