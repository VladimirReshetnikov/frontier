# Sharp prime deficits and root discriminant recovery

Research note, 28 November 2026. The mathematical proof is in `prime_deficit.pdf` (9 pages); the corresponding self-contained LaTeX source is `prime_deficit.tex`.

## Reproduce

- `pdflatex -interaction=nonstopmode -halt-on-error prime_deficit.tex` (run twice).
- `python -m pip install mpmath sympy` if dependencies are absent; `python check.py` reproduces `examples.csv` and the checks in `checks.log`.
- `source_map.tsv` records source locations and blob IDs retrieved through GitHub. Paths are relative to `Analysis/GeneralizedRiemannHypothesis` in `VladimirReshetnikov/ProveIt`.
- `formalization.md` specifies the existing Lean interface and new formalization obligations. No new Lean proof was compiled.

The theorem is derived from Dirichlet GRH as supplied by the upstream Lean theorem, using classical analytic number theory. Independent upstream kernel checks are reported in the cited verification record. The current ProveIt checkout was inspected, not rebuilt. The new theorem has a mathematical proof, not a formalized proof. The numerical checks test identities and closed-form evaluations only; they do not search all primes, certify maxima, verify GRH, or give a bound for the first near-extremal cutoff.

The target is the iterated limit (first x to infinity, then h to zero), not a simultaneous shrinking interval theorem. The exact profile determines the root discriminant, degree, two-torsion cardinality and totally real status of an abelian field, not necessarily its isomorphism class. A targeted literature search and review of names of incoming repository archives were performed; those binary archives were not read in full. Novelty is proposed, not established exhaustively. No repository files were modified.
