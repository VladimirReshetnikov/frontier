# Pair-swap universality for binary self-dual codes

Research note prepared for Vladimir Reshetnikov, November 29, 2026.

## Main result

Let `mu_n` be uniform on all **labelled** binary self-dual codes of length
`2n`. Draw a uniform binary orthogonal `n x n` matrix `Q`, generate the
code with matrix `[I | Q]`, and independently swap the two coordinates in
each of any prescribed `t <= n` matched pairs. Its law `nu_(n,t)` satisfies

```
TV(nu_(n,t), mu_n)
  <= min(1, 8 * (3/4)^(t/2) * sqrt(1 + 2^(t-n))).
```

As `n` grows, the total variation tends to zero **if and only if**
`t(n)` tends to infinity. For fixed `t`, the paper gives the exact limiting
distance as a finite average over all binary `t x t` matrices. Every
statistic invariant under the allowed swaps transfers with the same error.

This is an unconditional finite-linear-algebra theorem. It uses ideas
from the repository's regular-frame analysis, and does not assume RH,
GRH, or its newer multi-support Poisson theorem.

## Contents

- `paper.tex`, `paper.pdf`: complete statements, proofs, comparisons,
  consequences, and references.
- `code/verify.py`: exhaustive finite checks, exact likelihood and
  variance identities for all partial swap counts, Gram-fibre estimates,
  Gaussian-binomial inversion, and exact fixed-swap limiting profiles.
- `code/sample_codes.py`: reproducible graph, pair-randomized, and
  exact-uniform comparison samplers. Standard library only.
- `results/verification.json`: integer/rational verification results.
- `results/sampler_checks.json`: structural sampler checks through
  half-length 128.
- `results/sample_codes_example.json`: reproducible small examples.
- `review/independent_review.md`, `review/second_independent_review.md`:
  two separate mathematical reviews performed during this research session.
- `review/novelty_audit.md`: repository scope and primary-literature check.
- `provenance/source_manifest.json`: pinned source paths and hashes.
- `BUILD_STATUS.json`: validation and build status.
- `MANIFEST.sha256`: checksums of the deliverable files.

## Reproduce

Requirements: Python 3.10 or later; a normal TeX Live installation with
AMS mathematics, geometry, mathpazo, microtype, enumitem, booktabs, fancyhdr,
xurl, and hyperref. No Python third-party package is required.

```
make check
make pdf
python3 code/sample_codes.py --n 128 --ensemble paired --swap-count 32
```

`make check` exhaustively enumerates all orthogonal matrices through
dimension 6, all resulting self-dual codes through length 12, and
all binary matrices through size `4 x 4` for the residual-bias profiles.
It takes tens of seconds to a few minutes depending on hardware.
Use `python3 code/verify.py --max-n 5` for a shorter run; this replaces
the local verification JSON with the smaller run, so preserve the
supplied full record if it is needed.

The sampler uses a fixed seed by default for reproducibility.
Mathematical sampling guarantees assume independent uniform random bits;
this package makes no cryptographic implementation claim.

## Status and interpretation

The paper proves the all-size theorem. Finite computations check
normalizations and implementation details; they are not a substitute for
the proof. There is no Lean formalization or claim of external peer review.

The contribution is the restricted-pair-swap distributional comparison,
its exact fixed-swap profile, and its sharp divergence criterion.
Classical orthogonal parametrizations and exact uniform samplers already
exist. The targeted search found no matching result in the reviewed
repository and primary literature, but it does not certify worldwide
novelty or a prominent-conjecture breakthrough.

Repository revision reviewed:
`a385421fbe12f2b79297ad0fd97522313ce7b692`.

No repository mutation, commit, or pull request was made.
