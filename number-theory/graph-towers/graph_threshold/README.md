# Sharp loop thresholds in graph Iwasawa theory

- `report.tex` — complete LaTeX source, including proof and references.
- `report.pdf` — compiled research paper.
- `verify.py` — exact-arithmetic independent finite checks, Python 3 standard library only.
- `verification.json` — actual output of `python3 verify.py`.
- `MANIFEST.sha256` — checksums for all four files plus this README.

Reproduce:

```sh
pdflatex -interaction=nonstopmode -halt-on-error report.tex
pdflatex -interaction=nonstopmode -halt-on-error report.tex
python3 verify.py > verification.json
sha256sum -c MANIFEST.sha256  # PDF bytes may differ after rebuilding
```

Scope: the proof invokes published Cuoco–Monsky leading asymptotics and DuBose–Vallières eventual-polynomial theorem. The ProveIt all-rank onset upper bound is used only to obtain the matching upper estimate. The new threshold for the secondary coefficient and the rank-three binary onset threshold do not depend on RH/GRH. No new Lean proof is claimed. Priority beyond the targeted repository/literature review is not established. No repository changes were made.
