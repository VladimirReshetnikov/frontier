# Sharp phases and four-direction rigidity for integral Gram determinants

Prepared for Vladimir Reshetnikov, November 28, 2026.

## Main result

For a rank-two integer matrix A with n columns, let z count its zero two-column
minors, let D be the positive gcd of all its minors, and let
E = det(A A^T)/D^2. Set t = n(n-1)/2-z.

The paper proves the universal finite bound

    E >= max(t, 4t - 3 floor(n^2/3)).

It determines the asymptotic minimum with EXACTLY z zero minors:

    M(n,z_n)/n^2 -> 1-4c       if 5/36 <= c <= 1/6,
    M(n,z_n)/n^2 -> 1/2-c      if 1/6 <= c < 1/2,

whenever z_n/n^2 -> c. The exact-count class is proved nonempty eventually.
The same limiting law holds with at most z zero minors.

Writing Delta = E - 4t + 3 floor(n^2/3), the paper also proves that, when
Delta+1 <= n^2/100, deletion of at most

    sqrt(Delta/6) + 17(Delta+1)/(8n)

columns leaves only e1, e2, e1+e2, e1-e2, after signs and a unimodular change
of coordinates in the actual column lattice. The coefficient 1/sqrt(6)
is optimal. An explicit gap below density 5/36 proves that this is the
true lower saturation threshold.

All mathematical proofs are in paper.tex and paper.pdf. The main results
are unconditional and do not assume RH or GRH.

## What is included

- paper.tex, paper.pdf: complete proofs, examples, context, and a Lean roadmap.
- code/verify_core.py: an independent exact checker and a deterministic audit
  of 43,599 finite configurations, including actual lattice normalization.
- code/exact_witness.py: constructive exact-zero-count matrices, encoded using
  at most twelve vectors and their integer multiplicities.
- code/reproduce.py: checks the discrete base families, four-square
  certificates, sharp stability examples, and exact-count witnesses.
- code/make_figures.py: regenerates the explanatory mathematical plot.
- checks/: actual JSON verification receipts and exact compressed examples.
- sources/proveit_spn.tex: unchanged pinned source section that posed the
  macroscopic-zero question.
- sources/PROVEIT_LICENSE: the source's MIT-0 license.
- provenance.json: repository revision, blob identifiers, and claim boundary.
- SHA256SUMS.txt: integrity hashes for the packaged files.

## Reproduce

The mathematical checker and constructor need Python 3.10 or newer and no
third-party Python packages. Run from this directory:

    python3 code/verify_core.py --output checks/verification_core.json
    python3 code/reproduce.py

Create a new exact-count example:

    python3 code/exact_witness.py 1000000 --density 3/20 --output witness.json

The density argument means z = floor(density*n^2). To specify the exact zero
count directly:

    python3 code/exact_witness.py 1000000 --zeros 150000000000 --output witness.json

The constructor checks explicit sufficient size/range conditions and raises
a clear error if they do not hold. Failure of that sufficient condition
does not assert that no matrix exists.

Matrices are compressed: each JSON row gives a vector and a multiplicity.
For example, the 10^10-column witness occupies only twelve such rows.

The four-square implementation uses Legendre's three-square criterion as a
standard search shortcut. Every returned square decomposition is verified
by direct integer addition; the paper's existence proof uses Lagrange's
four-square theorem.

To regenerate the plot, install the packages in requirements-figures.txt
if needed, then run:

    python3 code/make_figures.py

Compile the paper using either a working Tectonic installation:

    tectonic paper.tex

or a conventional LaTeX installation with the packages listed in paper.tex:

    latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex

The supplied PDF was compiled and visually inspected. Plot creation uses
floating point only for drawing; no theorem depends on a plot.

## Interpretation and limitations

- The finite exact minimizers displayed in the paper are proved globally
  optimal by the lower bound.
- The large exact-count matrices are upper witnesses, not claimed finite
  minimizers.
- Finite computations supplement the universal mathematical proof.
- There is no new Lean kernel-checked proof in this archive. A precise
  formalization roadmap is included.
- The remaining density interval 0 < c < 5/36 is not solved here; the paper
  gives a strict lower gap above the parity line.
- The work answers part of ProveIt's question src:q:gram at commit
  d82bea5f4ce8299ab971c78277d2fa423b06ed6b.
- A targeted comparison with the inspected repository section and primary
  literature found no identical result. Publication priority is not
  certified, and not every incoming archive was examined.

The established Cauchy-Binet identity, lattice normalization, parity
three-coloring, four-square theorem, and hard-bound bimodular direction
counts are explicitly credited as prior ingredients.

