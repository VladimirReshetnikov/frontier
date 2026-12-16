# Rank-profile Fourier inequality and prime-generated matrix laws

Research note, 28 November 2026.

## Contents

- `paper.tex`: complete LaTeX source, including references and proofs.
- `paper.pdf`: compiled paper.
- `check_rank_profiles.py`: exact-arithmetic finite experiments over F_2, using only the Python standard library (Python 3.10 or later).
- `checks.txt`: actual output of the verification script.
- `formalization.md`: Lean implementation plan, proof decomposition, and limitations.
- `source_manifest.tsv`: GitHub source locations and blob IDs inspected for this note.
- `SHA256SUMS`: integrity hashes of the above files.

## Reproduce

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex
python3 check_rank_profiles.py
sha256sum -c SHA256SUMS
```

The first two commands regenerate the paper and the finite test output, respectively. PDF hashes may differ when rebuilt because of timestamps and TeX distribution changes. To verify the supplied bytes, run the last command before rebuilding.

## Mathematical status

The finite-group rank-profile inequality and binary sharpness theorem have full ordinary mathematical proofs; they do not assume RH. The prime-ratio theorem uses Dirichlet GRH and the classical uniform explicit-formula consequence for prime character sums. The note identifies the precise positive-type lemma in the Lean proof that motivated the result. The upstream GRH proof was independently checked as recorded at https://math.mit.edu/~drew/shortgrh/; no independent replay of the full source or new theorem was performed here. No Lean executable was available in this environment. The numerical checks are exact but limited to small finite cases. Priority in the literature has not been established, and no claim of beating general quasirandom-group mixing bounds or existing extractors is made.

No repository files were changed.
