# Eliminating scale in the enclosing tetrahedron problem

For a three-dimensional convex body K, let m(K) be the least volume of a tetrahedron containing it. This paper proves

    9/2 <= sup_K m(K)/vol(K) < 31/5 = 6.2 .

The upper bound is computer-assisted. The proof is self-contained apart from standard convex geometry and the accompanying computation. It uses the two supplied reports as background. Their numerical verifications are unnecessary for this run.

## Reading the paper

- Sections 2–5 give the geometry of the six supporting directions.
- Sections 6–7 remove the common row sum and solve the optimization over scale for each fixed shape.
- Sections 8–10 prove the finite tests, specify the subdivision and give the reference counts.
- Sections 11–13 verify a limitation of the star inequalities and exclude its example at every scale with a different family of tetrahedra.
- Appendix A bounds binary64 roundoff for the full verification. Appendix B describes the sample records and rational checks.

The source file **tetrahedral_shape.tex** compiles on its own, with the diagram, run statistics and references embedded. Run pdfLaTeX twice with a full TeX Live installation.

## Checking the archive

From this directory, first run the following commands on the archived files.

~~~
sha256sum -c SHA256SUMS
python3 replay.py samples.txt
python3 barrier.py
~~~

Use Python 3.10 or later with assertions enabled. Both scripts use only the standard library. The expected transcripts are **replay.txt** and **barrier.txt**.

The replay independently recovers the paths of 739 sampled terminal cells and rebuilds each certificate using rational arithmetic and integer root bounds. It reads the recorded candidate weights and grouping matrices. The rational script checks selected certificates only. The separate obstruction calculation covers all 65 integral partitions and all 432 Bernstein tests, and verifies the inequalities for the reweighted triangle.

## Repeating the full proof

On x86-64 with GNU C++ 14.2, OpenMP and ordinary IEEE 754 binary64 round-to-nearest arithmetic, run

~~~
sh run.sh 7 > new-run.txt
python3 replay.py samples.txt
~~~

The argument controls worker count. A full run can take several minutes or longer depending on the machine. The script rebuilds the executable and replaces **samples.txt**, so use a working copy to preserve the archived sample. To omit sample logging, after compilation run the executable without arguments.

The exhaustive verifier covers 93,170,431 cells, including 46,585,216 terminal cells in the reference run. Its standard output is **verification.txt**. Progress goes to standard error. Completion requires **PASS** on the last line. The sample is selected separately by each worker, so different schedules can give different samples. The number of cells can also vary with the compiler's search choices. The linear solver only proposes multipliers. Every acceptance checks the required inequalities with one-sided error allowances. The rejection count is the number of proposed certificates that failed the final margin test and led to subdivision.

This is a computational proof with explicit arithmetic assumptions. The archive contains the source that regenerates the full subdivision, the reference totals and a sample of certificates. It does not store the full tree or a proof-assistant development.

## Provenance

The geometric starting point comes from the supplied manuscripts *Signed edge weights and the volume of enclosing tetrahedra* and *Tangent-weighted stars and the bound 25/4 for enclosing tetrahedra*. The C++ code adapts the second manuscript's tree enumeration, grouping routines and linear program solver. The reciprocal tree support, scale reduction, separated coefficient estimates and product bound are developed in the paper. No external optimization library or network connection is needed.
