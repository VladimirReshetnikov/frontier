# Corrected edition of the total search and Nash equilibria paper

[Topic guide](../README.md) · [Corrected PDF](tfnp_equilibria_oracle_lp_corrected.pdf) · [Corrected LaTeX](tfnp_equilibria_oracle_lp_corrected.tex) · [Finite checks](test_clause_audit.py)

## What changed on 15 December 2026

Use this edition for Theorem 1.2(3), Proposition 2.5 and Section 4.3. The unmodified [archive guide](README.md), [original paper](tfnp_equilibria_oracle_lp.pdf) and [original source](tfnp_equilibria_oracle_lp.tex) record the 14 December version. Their claim that the unrestricted-width linear-clause hypothesis survives the paper’s own counting theorem is withdrawn in this editorial correction. The archive registry still describes the one original ZIP.

**Why the hypothesis fails.** Mark a subset of violated clauses with selector bits. For every assignment with at least one violation, toggling its first violated clause pairs even and odd subsets. A satisfying assignment contributes just the empty subset. Subtracting two 3-CNF counts therefore gives the exact answer. The encoding uses one selector per clause and one parity bit per prefix. The number of variables is linear in the sum of the original numbers of variables and clauses, even for long clauses.

- [Anthropic’s counting theorem](https://hexagonmath.org/2610.00577v1) is already Imported Theorem 2.1 of the original. Its variable bound gives subexponential time when the number of clauses is linear.
- [Xiaoyu Li, Proposition 6.1 and Appendix F](https://hexagonmath.org/2610.00613v2) obtains the same qualitative conclusion by branching on wide clauses.
- [Counting satisfying assignments of shallow circuits](../../sat/layer_count/layer_count.pdf) describes the inclusion–exclusion idea in Section 1. Corollary 1.3 also treats larger clause counts. The correction only needs the imported fixed-width counter.

**Which games are covered.** The clause-audit construction remains a valid reduction. Each satisfying assignment gives two equilibria, one with uniform literal strategies and one mixing with the anchor. Together with the strict anchor this gives exactly $1+2\#\mathrm{SAT}(\Phi)$ equilibria. Exact selection is NP-hard, and the constructed family has a subexponential algorithm under the counting input. The general dense problem receives no such upper bound. Section 4.3 also gives conditional lower bounds via the paper’s separate search hypotheses in Hypothesis 2.4.

**How to check the revision.** Compile the corrected source three times with pdfLaTeX in a separate build directory. Run `python -I -B test_clause_audit.py` with standard Python 3 for finite checks of the parity encoding and rational best-response inequalities. The checks cover 385 formulas, including 381 game instances. The uniqueness and exhaustiveness arguments are in Lemma 4.6. The numerical results in the archived package cover a separate sample.

[Return to Part IV of the complexity overview](../../complexity-overview.pdf)
