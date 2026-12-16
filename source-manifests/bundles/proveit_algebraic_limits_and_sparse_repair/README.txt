ALGEBRAIC GRAM LIMITS AND SPARSE POLYNOMIAL REPAIR
Two research extensions of Vladimir Reshetnikov's ProveIt project
Prepared November 28, 2026

START HERE

1. gram_limits/paper.pdf (11 pages), with matching paper.tex
   Algebraic phase structure for integral Gram determinants

2. sparse_repair/paper.pdf (16 pages), with matching paper.tex
   Sparse rescaling repairs polynomial recovery under symmetric noise

Both papers contain complete human-readable proofs and references. The
supporting programs use exact arithmetic. Neither result assumes RH or GRH.

RESULT 1: AN ALGEBRAIC LIMIT AT EVERY MACROSCOPIC DENSITY

For a rank-two 2-by-n integer matrix A, let z(A) count its zero two-column
minors and let D(A) be the positive gcd of all its minors. Minimize the
normalized Gram determinant det(A*A^T)/D(A)^2 under the exact constraint
z(A)=z. If z/n^2 tends to any c strictly between 0 and 1/2, the minimum
divided by n^2 has a limit H(2c). The paper proves:

- exact feasibility of every such integer zero count for large n;
- an effective uniform error of O(n^(3/2)) before dividing by n^2;
- reduction to a finite optimization on explicitly bounded primitive
  integer directions;
- local Lipschitz continuity and finitely many algebraic branches on every
  compact density interval;
- degree at most SIX for every branch and, at every rational density,
  degree at most SIX for the limiting value as an algebraic number.

The degree bound comes from the rank-three squared-determinant kernel.
The finite support bound makes the formerly unbounded lattice problem
amenable to exact real quantifier elimination. This is a terminating
mathematical algorithm, not a practical enumeration of every low-density
branch. The earlier explicit phases for c>=5/36 are credited and not claimed
as new. Three compressed exact-count construction witnesses are included;
the largest represents 100,000,003 columns. They are not claimed optimizers.

RESULT 2: A SHARP COST OF REPAIRING STATISTICALLY INVISIBLE COEFFICIENTS

Additive noise with a nontrivial period can hide an entire polynomial
subspace. The paper identifies this subspace exactly, proves the optimal
sample count for its identifiable quotient, and restores full recovery by
altering only a vanishing fraction of the probes.

For cubic polynomials over F4, a binary noise symmetry hides exactly
w=(n+1)^2 bits among B=2*binomial(n+3,3) coefficient bits. Ordinary probes
cannot recover those bits. Probes of the form omega*f(x)+Z can repair them.
For the fixed binary-symmetric quotient channel with capacity c and
information variance v, preserving the full optimal total sample count
through O(1) forces the sharp repair scale

  r = w/c + (1+o(1))*sqrt((w*v/c^3)*ln(m)).

The necessary bound allows adaptive measurements and multipliers, with a
pathwise probe cap. A matching construction uses one fixed multiplier.
The factor r/m is asymptotic to 3/n. For uniform F2 noise, both counts are
exact: m=B, r=w, with deterministic polynomial-time construction and decoding.

VERIFICATION AND REPRODUCTION

Each paper's directory includes source, PDF, a Makefile, verification code,
machine-readable check results, and an internal mathematical review.
The reviews were written by separate assistant workers; they are not external
peer review or machine-kernel verification. They found no outstanding gap.
No Lean development is supplied or claimed for these extensions.

Install Python 3.10+ and SymPy 1.14.0 for the Gram checks. Recovery checks
need only the Python standard library. From this archive's top directory:

  make checks

With a standard TeX installation and latexmk:

  make papers

The JSON outputs state tested sizes. The checks supplement the general
proofs; they are not evidence from a numerical fit. The general huge
quantifier-elimination instance has not been run, and no polynomial-time
noisy maximum-likelihood decoder is asserted.

SOURCES AND NOVELTY SCOPE

SOURCES.json pins the source commit, direct predecessor reports, and exact
Git blob/SHA-256 hashes. Both papers distinguish the new extensions from
classical inputs and already delivered results. A bounded source/literature
comparison supports novelty relative to the inspected material. It does not
establish worldwide priority or field-wide breakthrough status. The full
proofs and artifacts are supplied so those judgments can be independently
assessed.

SHA256SUMS authenticates every other file in this archive.
