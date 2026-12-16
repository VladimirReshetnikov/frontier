# Selected-cutoff determinant inequality in iPRA — research audit

**Commit audited:** [`161683ec208cf08df64e35d3e159e0d74dd7407f`](https://github.com/VladimirReshetnikov/RH/tree/161683ec208cf08df64e35d3e159e0d74dd7407f)

This is a mathematical obstruction audit and conditional finitary blueprint,
not a completed derivation of RH or of `T ≤ W + 10 U` at the selected tuple.
The ordinary reference comparison can be strengthened to 10, and with a
sharper allowance to 9 before rational readback. An eight-unit long row plus
the existing rounding reserve implies 10 in the arithmetic comparator.
The main unresolved work is bounded production of actual short, rank, local
projection/height and common determinant packets. The 11-unit scalar can
also bypass terminal volume witnesses at the near-bound consumer.

## Files

- `report.tex`, `report.pdf`: full report (LaTeX and compiled PDF).
- `frontier_nodes.tsv`, `frontier_edges.tsv`: 37-node focused mathematical
  statement/obligation graph. Edges include contracted dependencies and new
  proposed payment obligations, not merely direct kernel expression edges.
- `frontier.dot`, `frontier.svg`: visual version of the graph.
- `lean/TerminalTightAudit.lean`: proposed iPRA object-language derivations of
  tighter comparison and two-level payment.
- `lean/Scalar11TransferAudit.lean`: proposed direct scalar sibling consumer.
- `lean/ReferenceNine.patch.txt`: localized **reference-only** strengthening.
- `tools/scalar11_route.md`: propagation instructions; only first sibling is
  supplied in Lean.
- `tools/AuditDependencies.lean`: proposed reference-only expression graph
  extractor; marks missing bodies. It has not been run.
- `tools/import_inventory.py`: reproducible lexical import/declaration
  inventory on a clone. Lexical names are not fully qualified; external
  imports and unreviewed declarations are explicitly identified.
- `tools/check_comparisons.py`, `validation.txt`: executed integer algebra
  regression checks, not a Lean verification or proof of the open inequality.

## Reproduce

```
pdflatex -interaction=nonstopmode -halt-on-error report.tex
pdflatex -interaction=nonstopmode -halt-on-error report.tex
python tools/check_comparisons.py
python tools/import_inventory.py /path/to/RH output_inventory
```

For Lean, use the respective existing projects and pinned toolchains. Copy the
first two Lean files into a test location in the iPRA project and run its
`lake env lean <file>` command. Run the dependency extractor separately from
the reference project (copy the file into that project, then `lake env lean
AuditDependencies.lean`); inspect `#print axioms` and the JSONL output. The
Lean artifacts are proposed patches, not compiled or kernel-certified here:
this runtime did not have a Lean executable and could not clone the repo via
container networking. Source was accessed through the GitHub connector.

## Key source locations (pinned)

- [MainInequality](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/MainInequality.lean)
- [LongForms](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Determinant/Twist/LongForms.lean)
- [PrimeSums](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Reduction/PrimeSums.lean)
- [Selmer/Line](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/grh/Lean/grh/src/New/Congruences/Selmer/Line.lean)
- [TerminalScalarReduction](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/pra/Derivations/Lean/IPRADerivations/AnalyticNumberTheory/GRH/Completion/TerminalScalarReduction.lean)
- [TerminalJoinCeiling](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/pra/Derivations/Lean/IPRADerivations/AnalyticNumberTheory/GRH/Completion/TerminalJoinCeiling.lean)
- [GRH-CLAIMS](https://github.com/VladimirReshetnikov/RH/blob/161683ec208cf08df64e35d3e159e0d74dd7407f/pra/Derivations/GRH-CLAIMS.md)

No repository mutations were made. The full reference declaration closure
was not exhaustively classified; use the extractor to build it in the correct
reference environment. The report identifies a specific missing effective
replacement, not a proof that no such replacement can exist.
