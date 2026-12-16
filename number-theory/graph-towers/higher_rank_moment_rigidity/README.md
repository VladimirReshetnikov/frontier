# Sharp higher-rank moment rigidity

Research note for ProveIt, 29 November 2026.

## Contents

- `moment_rigidity.tex`: complete LaTeX manuscript, with proofs and references.
- `moment_rigidity.pdf`: compiled manuscript.
- `verify.py`: independent exact-arithmetic checks of worked examples.
- `verification.txt`: actual successful run of the script.
- `Makefile`: reproducible local build and check targets.
- `SHA256SUMS`: integrity checks for the delivered files.

## Results and dependencies

The sharp determinant bound `d*t <= N <= m` is unconditional, where `N` is the number of nonzero steps. The saturated classification for finite fields uses the linear Kneser inequality of Mirandola and Zémor. The large-prime existence argument uses standard complete intersection geometry and Hasse–Weil. The graph-tower theorem is derived from the character decomposition and matrix-tree theorem. The final prime-counting error estimate is explicitly conditional on Dirichlet GRH, as in the source project.

Source inspected through GitHub: https://github.com/VladimirReshetnikov/ProveIt/blob/68138804e46e43056c84fcf431a7e93e175ee3dd/Analysis/GeneralizedRiemannHypothesis/Article/sections/gra.tex (blob SHA 3eada5eb1cc95b2590223a4d9d223699d65765a4). Relevant labels: `gra:thm:moments`, `gra:thm:rigidity`, `gra:thm:barriercurve`, `gra:sec:open`.

## Reproduction

Run `make` with pdfLaTeX (standard AMS, Latin Modern, geometry, hyperref, booktabs, microtype packages) and Python 3.8 or later. Or use:

```
pdflatex -interaction=nonstopmode -halt-on-error moment_rigidity.tex
pdflatex -interaction=nonstopmode -halt-on-error moment_rigidity.tex
python3 verify.py
sha256sum -c SHA256SUMS  # check original delivered bytes, before rebuilding
```

The tests use exact modular or integer arithmetic; there are no third-party Python dependencies. They do not prove the general theorems. The favorable-class computed maxima use the proved classification; they are not brute-force maxima over all lists.

## Scope and status

The manuscript gives a sharp universal bound and a saturated classification for `m = d*s`, `s >= 3`, with an exact dichotomy for sufficiently large primes. The nondivisible length case at unfavorable primes, the exact unfavorable-class graph maximum, and the independent graph-onset question remain open here. This is a mathematical research manuscript, not a Lean formalization or a peer-reviewed publication. Worldwide novelty has not been established by an exhaustive search. No repository files were modified.
