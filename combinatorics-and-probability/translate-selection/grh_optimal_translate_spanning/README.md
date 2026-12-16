# Optimal translate spanning under the GRH source moment bounds

Research note, 28 November 2026.

## Contents
- `optimal_translate_spanning.tex`: complete LaTeX source, including mathematical proofs, source references and further questions.
- `optimal_translate_spanning.pdf`: compiled article.
- `check_spanning.py`: standard-library Python 3 checks (exact rational arithmetic, exhaustive small cyclic examples, projective planes, numerical source-budget sanity checks).
- `checks.json`: actual output of the executed script.
- `SHA256SUMS`: file integrity manifest.

## Main result
With the source near-isometry defect u, second-moment defect v, and source/target dimensions s,d, put L=(1-u)s and R=max(L,(1-u)^2 d/(1+v)). There is always a set of at most t translates spanning at least ceil(R*(1-(1-L/R)^t)) dimensions. The expectation before rounding has the same lower bound. Cyclic coordinate examples match the universal bound up to O_t(sqrt(d log d)), giving the asymptotic minimax law at fixed t and fixed positive limiting s/d. Exact finite minimax is not generally settled.

The main proof uses the source covariance identity, spectral clipping, Lieb trace concavity, scalar Jensen, and an extremal random-set argument. It is unconditional: no hypothesis on zeros is required. Lieb concavity and bounded differences are cited established theorems. The proposed source integration uses the *current* stopping target 1-1/K, not the older target in the Article. We did not rebuild Lean or verify a new formalization. Some previous proposals address centered covariance and improved greedy bounds; priority is not asserted for those ideas. The matching minimax law is the contribution targeted here.

## Reproduce
From this directory:

```sh
pdflatex -interaction=nonstopmode -halt-on-error optimal_translate_spanning.tex
pdflatex -interaction=nonstopmode -halt-on-error optimal_translate_spanning.tex
python3 check_spanning.py > checks.reproduced.json
cmp checks.json checks.reproduced.json
sha256sum -c SHA256SUMS
```

The script passed 31,904 exact scalar inequalities, 8,100 rounded-construction tests, 169 exhaustive cyclic minimax cases, and the four finite projective-plane cases q=2,3,5,7. It also tested 20 source-budget parameter cases. Tests are illustrative, not an independent proof of the trace inequality. The source-budget schedule uses floating-point log only to choose a trial integer t; the resulting rank inequality is checked using rational arithmetic.

## Source trace
Repository paths are relative to `Analysis/GeneralizedRiemannHypothesis/` in `VladimirReshetnikov/ProveIt` on the main branch, fetched via GitHub. Blob hashes document the files actually inspected:

| Path | Blob SHA |
|---|---|
| `Lean/grh/src/New/Spanning/SecondMoment/FewTranslates.lean` | `d2484c22de0e6be37a7a08229d0e9e4408549255` |
| `Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean` | `4b47ff63873e2e0b0a349be79900a1e47e5b1933` |
| `Lean/grh/src/New/Reduction/ShortAndEnough.lean` | `0b9d0ed7fe4403c245926abd53b81fb26ba853d6` |
| `docs/guide/chapters/rank.tex` | `5412a5ea4dc993dfbf7132fedbc9b5abfc7ac11a` |
| `Article/sections/spn.tex` | `c73b6febb4930ce7381df22806077baf35e387f0` |

No repository files have been changed.
