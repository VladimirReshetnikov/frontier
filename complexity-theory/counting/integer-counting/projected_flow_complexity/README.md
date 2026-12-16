# Counting distinct observations of optimal submodular flows

Research note, 2 December 2026. The central recent premise is OpenAI result 114.1 (binary-capacity common integer polymatroid bases). It is assumed correct as requested. The geometric elimination theorem and reductions are proved in the paper; a worldwide novelty claim is not made.

Corollary 7.2 extends the projection and optimization results to finite crossing-submodular balances using [effective full truncation](../submodular_flow_research/paper.tex). One projected-rank evaluation uses one query to the fully submodular rank. Implementing a truncated-rank query may take polynomially many original oracle calls.

## Contents

- `paper.tex` — complete self-contained LaTeX source (uses standard TeX Live packages).
- `paper.pdf` — compiled 12-page paper.
- `verify.py` — exact finite enumeration checks; standard Python 3 only.
- `verification.txt` — output of the executed tests.
- `sources.md` — source scope and dependency ledger.

## Reproduce

```sh
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
python3 verify.py
```

The script checks the projection rank, binary-capacity port representation, exposed-face optimum identity, laminar measurement lift and a three-partition obstruction. It is intentionally an exponential-time small-instance tester, not an implementation of the assumed FPRAS, exact LP or submodular minimization. No Lean formalization is included. The theoretical algorithm has polynomial binary-size complexity, not an optimized numerical exponent.
