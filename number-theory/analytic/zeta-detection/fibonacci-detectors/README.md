# Fibonacci bounds for zero multiplicities in detecting subfields

This research note improves the coefficient in ProveIt's abelian detecting-field theorem from `5^r` to the Fibonacci number `F_(3r+2)`, using the same subgroup `H = C_3^r` and the same fixed field. It gives a complete uniform proof and an explicit positive integral decomposition into characters induced from linear characters.

The arithmetic conclusion is unconditional. It strengthens zero-multiplicity domination and does not prove a new Riemann hypothesis. Global optimality and exhaustive literature priority are not claimed.

## Files

- `paper.tex`: self-contained LaTeX source.
- `paper.pdf`: compiled paper.
- `code/verify.py`: exact checks using only the Python standard library.
- `data/verification.json`: successful finite-identity and coefficient checks.
- `data/bounds.csv`: comparison of old and new coefficients for `1 <= r <= 30`.

## Reproduce

Run the exact checks from this directory:

```sh
python3 code/verify.py
```

Compile the paper with a standard TeX Live or MiKTeX installation:

```sh
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```

The verifier enumerates the small inducing groups in the five-letter, eight-letter, and four-letter identities. Cyclotomic weights are handled exactly in the ring `Z[omega]`, where `omega^2 + omega + 1 = 0`. It also checks every coefficient of the stated uniform character certificate for `1 <= r <= 100`. These computations accompany the proof for all `r`; finite checking is not used as an induction substitute.

## Repository source

The starting theorem and five-letter identity are in `Analysis/GeneralizedRiemannHypothesis/Article/sections/nab.tex` at revision `a385421fbe12f2b79297ad0fd97522313ce7b692`, labels `nab:thm:lowdegree` and `nab:lem:a5`. The improvement addresses the constant left open in `nab:q:lowdegree`.

No Lean formalization of the new theorem is claimed.
