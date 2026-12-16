DIRICHLET ZEROS FROM SPARSE PRIMES
Research papers, LaTeX sources, finite checks and recorded output

Start with 01-prime-octaves/prime_octaves.pdf (6 pages).

1. All Dirichlet zero multiplicities from one prime count per octave
   One real, explicitly weighted ordinary-prime count per dyadic octave
   recovers every signed nontrivial zero with character and multiplicity,
   for all conductors at once. The union of the sampling windows has
   relative density zero among the primes. Theorem 1 gives the recovery
   formula. Lemma 2 controls frequencies that an exact dyadic grid would
   confuse. Lemma 3 proves the correction for restricting the observations
   to ordinary primes. The input is Dirichlet GRH.

2. Recovering signed Dirichlet zero ordinates with one real moment sequence
   The centers can instead be exact powers of two if the experiment is
   allowed repeated applications of one fixed compact operator. For each
   character, real upper limits of its filtered prime sums determine every
   signed ordinate. Section 4 gives a finite observation bound and a noise
   estimate. The input is Dirichlet GRH.

3. Multiplicity and the sharp endpoint of sparse spectral moments
   A necessary and sufficient multiplicity rule determines when a
   finite-moment bound on the largest spectral value is sharp. It resolves
   the tied-tail question in the ProveIt article. The abstract theorem is
   unconditional. Applied under RH to Taylor data of xi at 1/2, it gives
   a criterion for simplicity of all nontrivial zeta zeros. The paper proves
   the equivalence. The simplicity assertion itself remains open.

4. A strict prime-power bias at every scale
   A positive smoothing of Ramanujan's prime-power coefficients is always
   negative. The paper also proves strict logarithmic concavity of |L(s)|
   between its real zeros and classifies every real critical point. A
   mixed-Poisson law represents its consecutive special-value differences.
   The stated eta-product extension includes the conductor-11 elliptic
   curve in the paper. These results reuse the transform idea and require
   no zero-location hypothesis.

Each numbered directory contains its standalone .tex and matching .pdf.
Compile from that directory with pdfLaTeX twice using a normal TeX Live
installation, including Latin Modern, amsmath, mathtools and microtype.
No external figure, bibliography database or repository checkout is needed.

To reproduce the checks, run the commands below from the respective folders.
The saved .txt files record the outputs used in preparing this archive.

  01-prime-octaves
    python check_octaves.py             (Python standard library)
    python check_zeta_trace.py          (SciPy and mpmath)
  02-one-filter
    python check_filter.py              (Python standard library)
  03-moment-endpoints
    python check_endpoint.py            (SymPy)
  04-ramanujan
    python check_ramanujan.py           (mpmath)

The main checker verifies the grid, the Fourier kernel and binary label
decoding, evaluates actual prime counts, and separates two deliberately
aliased synthetic frequencies. The second checker evaluates a twice-smoothed
zeta identity independently using prime powers and numerically computed
zeta zeros. The arithmetic and spectral sides differ by 2.22e-7 when the
zero sum is truncated to the first 50 conjugate pairs and 17 trivial zeros.
These examples illustrate formulas proved in the papers.

DEPENDENCIES AND ATTRIBUTION
The main paper uses the Dirichlet critical-line theorem exported in
Vladimir Reshetnikov's ProveIt, read at commit
5de4aafaf8fc5d50e4050a970dee52284c41c8ba. The underlying proof is
credited to Levent Alpöge with Claude. The guide's chapter "The transform
of the remainder" and the Lean file New/Reduction/Zeros/PrimeError.lean
supply the logarithmic-derivative residue idea. The existing ProveIt
article and related published work are cited in each paper. The independent
upstream Lean verification record is https://math.mit.edu/~drew/shortgrh/.
The proofs in this archive are mathematical manuscripts. The included
scripts perform finite checks. A separate Lean formalization of these new
results and a fresh replay of ProveIt's dependency graph were outside
the verification performed here.
