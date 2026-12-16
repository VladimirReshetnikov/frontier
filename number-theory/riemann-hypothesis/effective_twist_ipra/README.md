# Effective auxiliary quadratic twist — research packet

- `report.pdf`: research report, with explicit classical selection theorem, finite rational certificate specification, proposed iPRA derivation strategy and source audit.
- `report.tex`: complete LaTeX source; run `pdflatex report.tex` twice (standard TeX Live packages, including `xurl`).
- `CLAIM_ROW.md`: proposed one-line claims ledger entry; not a checked module.
- `certificate_blueprint.py`: exact rational reference implementation of the bounded table-test interface and succinct representation of the astronomical constants. Run `python3 certificate_blueprint.py`. The test data are synthetic; this is not a port of the repository evaluators, a genuine twist search, or a formal proof checker.
- `checks.txt`: output of the Python self-test.

Repository snapshot inspected: `161683ec208cf08df64e35d3e159e0d74dd7407f` (some initial reads used `main`). No modifications to either project, and no new Lean build was performed. The classical theorem is proved using the explicit prime-progression result cited in the report and ordinary analytic identities from the blueprint. The finite success theorem remains open in iPRA; the report identifies the precise additional analytic/number-theoretic obligations and the conditional finite receiver proof. Neither an internal proof of twist choice nor the final closed RH judgment is claimed.

All new bound constants were chosen conservatively for transparent arithmetic, not computational efficiency. The certificate mesh and stage are auxiliary, frozen before the production mesh and precision. The supplied program intentionally refuses to materialize the giant bounds by default.
