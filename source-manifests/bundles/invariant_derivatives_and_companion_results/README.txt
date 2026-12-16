Three results from the Dirichlet GRH proof and its guide
=====================================================

Start with invariant_derivatives/invariant_derivatives.pdf. Each directory
contains a stand-alone LaTeX source and its compiled PDF.

1. Exact divisibility of invariant derivatives at height two
   Theorem 1 gives the optimal exponent at each positive order. Theorem 5
   constructs a single local parameter attaining all those minima. Corollary 7
   gives an integer sequence whose exact valuations distinguish the split
   and inert odd primes of Q(i). The proof uses the local formal-group idea
   in the guide and the superadditivity in OneCurve.lean. It is unconditional.

2. Reading Dirichlet zeros at exact powers of two (dyadic_zeros/dyadic.pdf)
   A single analytic weight resolves coincident sample phases with precision
   exp(-C H) through zero height H. The earlier Gaussian construction used
   precision of order exp(-c H^2), up to polynomial factors. Ordinary primes suffice. The analytic input is the stated
   Dirichlet GRH. The weight is existential and the precision result concerns
   a limiting Fourier coefficient at an exact phase. A finite sample-length
   bound remains open.

3. The smallest bipartite cactus with prescribed Smith torsion
   (cactus_torsion/cactus_phase.pdf). The minimum for a group of order 2^s
   is 6s vertices, except that an elementary abelian group of rank s >= 2
   requires 6s+2. The paper also classifies cyclic minimizers and gives the
   sharp order of the smallest equal-rank, equal-order pair whose phase laws
   first distinguish it modulo 2^k. Its starting point is the guide's finite
   Fourier path model. It is unconditional.

Reproduction
------------
Compile any .tex file twice from its own directory with pdfLaTeX. Standard
TeX Live packages suffice. The primary paper's scripts in checks/ use only
the Python standard library. Run each script with Python 3.9 or later. The
.json files are their expected outputs. check_honda.py uses direct integer
differentiation of the Honda logarithm. check_adapted_witness.py verifies
the coordinate construction on the lemniscate. The other two scripts use
integer arithmetic on the guide's curve. The dyadic finite experiments use
the standard library. The cactus exact Smith-form checks also require SymPy.
Both companion scripts write their results to standard output.

References and verification
---------------------------
The papers give links to the source files at immutable GitHub revisions and
to the closest work located. They give mathematical proofs and finite
computational checks. The new theorems have not been formalized in Lean.
The source Lean development was consulted without repeating its kernel build.
Priority has not been established by an exhaustive literature review.
