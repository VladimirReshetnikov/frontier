# Zeros and poles of Dirichlet quotients in shrinking prime-phase windows

Research note for ProveIt, 28 November 2026.

## Main result

For a fixed family of r distinct pairs (primitive Dirichlet character, real vertical shift), write m_j(t) for critical-line zero multiplicities. For any balanced real unit vector u, put z_u(t) = sum_j u_j m_j(t). Under Dirichlet GRH, in a height interval (T,T+H] and any moving box U of phases t log b (mod 2 pi) for a fixed finite set of primes b, each of the positive and negative parts of z_u has mass at least

    (1/(200 pi r) - o(1)) vol(U) H (log H)^2 / log T,

where the volume is normalized Haar volume. The hypotheses are 1 <= H <= T, log H / sqrt(log T) -> infinity, and min(side lengths) log H / log log T -> infinity (no side-length restriction for the empty phase set). In power-length windows the lower bound has the full order vol(U) H log T, which is also the order of the pooled zero mass in the box. This includes zeros and poles of zeta(s)/zeta(s+i tau) for any fixed nonzero tau. Further corollaries establish a deletion-robust convex balancing property and quantitative estimates for the positive and negative residues of the supplied proof's ramp transform.

The note strengthens the existing ProveIt phase-box theorem `zer:thm:phasebox` (which treats a particular twist difference with fixed boxes and a lower bound of order H log log T). It does not supersede results for shorter windows or stronger distinct-ordinate counts.

## Files and reproducibility

- `paper.tex`: standalone LaTeX research paper with statements, classical proofs, comparison with previous work, scope and further questions.
- `paper.pdf`: compiled paper.
- `source-map.tsv`: Git commit and blob references for source declarations and earlier article results examined.
- `check_identities.py`: exact-arithmetic tests of the finite frequency algebra, coefficient alignment, and constants in the proof. These are supporting checks only, not a computational proof of GRH or of the analytic estimates.
- `checks.txt`: output of the exact-arithmetic tests.
- `Makefile`: build and check commands.
- `SHA256SUMS`: checksums of the above files.

Run `make pdf` (requires a standard TeX Live installation with pdfLaTeX, lmodern, amsmath, hyperref, fancyhdr, and microtype); or `pdflatex paper.tex` twice. Run `make check` using Python 3 (standard library only). Run `sha256sum -c SHA256SUMS` before rebuilding to check the delivered files.

## Status and assumptions

The source review used the GitHub connector at ProveIt commit `b5eb5559120cbe72ebd14e2ee5fe04fe99fb64d7`. The exact GRH statement used is the exported Dirichlet critical-line theorem in `Lean/grh/src/Main.lean`. The current checkout was not rebuilt or replayed in Lean; no Lean formalization of the new result is claimed. The analytic argument uses that GRH statement and standard Dirichlet L-function theory. Counts are of signed multiplicity after exact cancellation, not necessarily genuinely unshared distinct zeros. Families and phase primes are fixed. The comparison with the cited repository results was made directly, but a claim of global literature priority has not been established.
