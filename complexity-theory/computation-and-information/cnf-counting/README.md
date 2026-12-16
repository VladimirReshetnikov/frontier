# Counting and lower bounds for dense circuits

[Complexity theory](../../README.md) · [Computation and information](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

For the exact counting algorithms used as inputs and their precision requirements, see [subexponential SAT and exact contraction](../../subexponential-sat/README.md).

Follow the reduction from dense gates to signed counts. Width, ambiguity and the number of attainable outputs lead to distinct charges. For variable and cycle parameters see SAT.

**Reading order.** The dense CNF reduction prices long clauses. Mixed gates, bounded ambiguity and finite spectra give different extensions. For contraction by incidence blocks see study 18.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 48 | [Counting circuits with dense CNF gates](dense_cnf_gate_complexity/README.md) | Two bounded-width counts suffice. Only long clauses add to the variable budget beyond the input and gate terms. | [PDF](dense_cnf_gate_complexity/paper.pdf) · [TeX](dense_cnf_gate_complexity/paper.tex) |
| 49 | [Dense mixed circuits with modular readouts](dense_mixed_circuit_research/README.md) | The counting bound separates dense DNF and CNF gates from exceptional weighted modular gates. | [PDF](dense_mixed_circuit_research/main.pdf) · [TeX](dense_mixed_circuit_research/main.tex) |
| 50 | [Existential gates with bounded ambiguity](ambiguity_gate_complexity/README.md) | Signed subsets of witnesses yield a simultaneous tradeoff between gate width, private bits and ambiguity. | [PDF](ambiguity_gate_complexity/paper.pdf) · [TeX](ambiguity_gate_complexity/paper.tex) |
| 51 | [Finite spectra in counting and quantum circuits](finite_spectrum_circuit_bounds/README.md) | Moment decoding trades the number of attainable signed counts or acceptance probabilities against circuit size. | [PDF](finite_spectrum_circuit_bounds/paper.pdf) · [TeX](finite_spectrum_circuit_bounds/paper.tex) |
| 52 | [Interactive proofs for dense model counting](dense_counting_interactive_proofs_2026-12-02/README.md) | Residual-scope compression and small-prime sum-check reduce honest-prover costs for dense 2-CNF, independent sets and fixed-color counting under a model-counting assumption. | [PDF](dense_counting_interactive_proofs_2026-12-02/paper.pdf) · [TeX](dense_counting_interactive_proofs_2026-12-02/paper.tex) |
| 53 | [Signed rational counting with dense hard clauses](weighted_counting_transfer/README.md) | A digit-sum compiler separates hard-clause density and rational weight precision from the exponential parameter. Applications include postselected quantum computations. | [PDF](weighted_counting_transfer/paper.pdf) · [TeX](weighted_counting_transfer/paper.tex) |

See also [41 · Clause-sensitive SAT and a circuit lower bound](../circuits/clause-sensitive-circuit-bounds/paper.pdf).

## Related topics

[Boolean and arithmetic circuits](../circuits/README.md) · [Automata, search and proof systems](../models-and-reductions/README.md) · [Sign-rank of projective incidence](../sign-rank/README.md) · [Queries, testing and Boolean degree](../query-complexity/README.md) · [Channel inference and population recovery](../population-recovery/README.md) · [SAT, Max-SAT and circuit counting](../../counting/sat/README.md)

With no exceptional gates and modulus two, study 49 covers the width-only counting regime of 48 after De Morgan duality. Keep the two-count construction for its tail of long clauses. Study 51 specializes to binary circuits via outputs (f, 0) without witnesses, under the stronger counting premise. See study 41 for the decision-only transfer.
