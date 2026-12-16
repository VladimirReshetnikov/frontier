RIGIDITY OF POLYNOMIALLY SAMPLED DIRICHLET MAGNITUDES
Research prepared for Vladimir Reshetnikov, 29 November 2026

Read paper/magnitude_rigidity.pdf first. The complete mathematical source is
paper/magnitude_rigidity.tex with its neighboring input sections.

MAIN RESULTS
1. Distinct finite integer packets of primitive Dirichlet L-functions have
   equal calibrated magnitudes at a density-zero set of polynomial samples.
   Arbitrary fixed finite Euler omissions are allowed; all assertions assume sigma>1.
2. The discrepancy law is compactly supported and C-infinity, with an
   explicit bounded-density estimate and stretched-exponential Fourier decay.
3. Any retained positive-upper-density index set identifies the packet.
   A finite dictionary has the sharp asymptotic budget erased+2*corrupted<1.
4. Common Euler omissions give a joint smooth law of exactly the rank of
   the packet exponent matrix. All positive-density polynomial relations
   are classified by the exponent matrix and calibration constants.
5. Every polynomially sampled zeta second moment in sigma>1 is evaluated by
   a finite Poisson-kernel average. The exact quadratic example is
   (65/63)*zeta(4)=13*pi^4/1134, not the generic zeta(4).

STATUS
Complete human-readable proofs; independent mathematical review included.
Unconditional: the new results use no RH or GRH input. They transfer the
repository's real-observable/prime-frequency ideas and extend its incoming
Dirichlet magnitude-recovery report. The numerical demonstrations are not
proofs of limiting statements. No complete Lean formalization is claimed.
Novelty is assessed relative to the inspected repository and a targeted
literature comparison; historical priority or major-breakthrough status
has not been established.

REPRODUCE
  cd paper
  pdflatex -interaction=nonstopmode -halt-on-error magnitude_rigidity.tex
  pdflatex -interaction=nonstopmode -halt-on-error magnitude_rigidity.tex

From the archive's top-level directory:
  python3 checks/exact_checks.py
  python3 checks/numerical_demo.py

The exact checks require Python 3 and SymPy. The numerical demonstration
also requires NumPy, SciPy, and Matplotlib. See checks/requirements.txt.
Checks write their results to data/ and figures/.

SCOPE
The same known polynomial schedule is used for all candidates. Error and
erasure budgets have explicit density conventions in the paper. The
primitive packet is identifiable even when finite omitted Euler sets are
unknown, but those nuisance sets need not be separately identifiable.
The finite decoder assumes a finite specified list of candidate functions.
A qualitative noise tolerance can be uniform over schedules; a finite
observation horizon cannot be. All results are in the absolute-convergence
half-plane sigma>1.

SOURCE SNAPSHOT
Repository: https://github.com/VladimirReshetnikov/ProveIt
Commit: ef7dd0cf7be1ded73d26ec52e8b00e030a50c792
Subtree: Analysis/GeneralizedRiemannHypothesis
The archive contains hashes and source links, not a copy of the repository.

CONTENTS
paper/    Complete LaTeX source and compiled PDF.
checks/   Reproducible exact checks and a numerical demonstration.
data/     Check outputs, numerical data, source manifest, and build status.
figures/  Standalone figures and previews.
notes/    Independent mathematical reviews and novelty/dependency notes.
SHA256SUMS.txt  Checksums of the delivered files.
