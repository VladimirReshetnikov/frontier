# Sharp cancellation windows at stretched-exponential accuracy

Research archive prepared for Vladimir Reshetnikov, 28 November 2026.

## Main result

For each fixed theta > 0, a schedule [T,T+h(T)] guarantees a value at most
exp(-T^theta), eventually for every polynomially bounded real function whose
one-sided Laplace transform is analytic near zero, if and only if
h(T)/T^theta tends to infinity.

For continuous functions, the same equivalence holds for absolute error:
there is a point with |f(t)| <= exp(-T^theta).

The quantifier over all functions includes arbitrarily small analytic radii.
For any one fixed finite family and 0 < theta < 1, a sufficiently large
constant multiple of T^theta suffices.

The hard lower result constructs a single real Schwartz function with a
smooth compactly supported Fourier transform in two fixed bands away from
zero. It remains above exp(-T_j^theta) on infinitely many intervals of
length comparable to T_j^theta. Its global supremum and L1 norm can both
be at most one. Every polynomial moment over the whole real line vanishes.

The upper proof uses an explicit truncated Gamma distribution and a
Cauchy circle that needs only a local analytic germ. The paper also gives
simultaneous positive averaging, growing coefficient budgets, a
frequency-gap width-height estimate, and a transfer to the repository's
smoothed prime remainders.

## What is new relative to the inspected repository

The existing logarithmic-cutoff report explicitly asks for the optimal
windows at exp(-T^theta) accuracy and for a short Gamma-only proof.
The existing sinc-kernel upper estimate already implies the upper scale.
This archive credits that fact. Its main addition is the matching
single-function Schwartz obstruction and exact schedule classification;
the expanding-circle Gamma proof is an independent alternative.

See notes/NOVELTY.md for the comparison and notes/PROVENANCE.json for
pinned source identifiers. Worldwide priority for the exact formulation
has not been established by the bounded search.

## Files

- cutoff_frontier.pdf: complete paper.
- cutoff_frontier.tex and sections/: editable LaTeX source.
- figures/: exact-formula diagrams, packet illustration, and error note.
- code/verify.py: exact finite algebra checks and optional numerical checks.
- code/make_figures.py: reproduces the figures.
- notes/check_results.json: actual output of the verification run.
- notes/FORMALIZATION.md: Lean integration plan and remaining obligations.
- notes/NOVELTY.md and notes/PROVENANCE.json: source and originality scope.
- build.sh: ordinary LaTeX build command.
- SHA256SUMS.txt: hashes of the packaged files.

## Rebuild and check

From this directory, with a standard TeX Live installation:

    latexmk -pdf -interaction=nonstopmode -halt-on-error cutoff_frontier.tex

The bibliography is included in the main source; BibTeX is not required.
The source uses standard article, geometry, Latin Modern, AMS packages,
mathtools, microtype, graphicx, booktabs, enumitem, hyperref, and bookmark.

Exact finite checks require Python 3.10 or later and only the standard library:

    python3 code/verify.py

Optional numerical diagnostics require mpmath:

    python3 code/verify.py --numeric --output notes/check_results.json

Figure regeneration requires numpy, matplotlib, and mpmath:

    python3 code/make_figures.py

## Verification boundary

The mathematical proof is in the paper. The code checks finite identities,
constants, and numerical examples; it does not replace the infinite-series
proof or certify the universal quantifiers. No new Lean proof, Lean build,
or kernel replay is claimed.

The repository was inspected at commit
d82bea5f4ce8299ab971c78277d2fa423b06ed6b.
The new analytic theorem is unconditional and does not assume RH or GRH.
The prime-remainder corollary uses the explicitly identified source lemmas.
