# The Riemann hypothesis in PRA and iPRA

[Library](../../README.md) › [Number theory](../README.md) · [Archive registry](../../REGISTRY.md)

These reports trace proposed reductions to primitive recursive arithmetic and its intuitionistic form. Start with the two source reviews. The remaining pairs isolate specific obligations. Check the authors’ status notes for which parts were formalized and which remain conditional.

**Reading order.** The two source reviews form a sequence. The December 14 review revisits nine tasks from December 13. The December 10 documents study three separate components in pairs, covering the twist, determinant and Landau continuation.

The tables below follow the subject matter. ZIP modification times are in Pacific time. See the [registry](../../REGISTRY.md) for exact chronological order.

## Lean source reviews and proof plans

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [A proposed iPRA derivation of ordinary RH](rh_ipra_last_mile/README.md) | Reviews the Lean formalization of the Riemann hypothesis and outlines remaining obligations involving nonstandard inputs, theta coefficients, and determinant bounds. | [PDF](rh_ipra_last_mile/rh_ipra_last_mile.pdf) · [TeX](rh_ipra_last_mile/rh_ipra_last_mile.tex) | 2026-12-13 20:41:34 |
| [Local rank obstructions in the RH proof plan](rh_ipra_frontier/README.md) | Revisits the Riemann hypothesis proof plan in Lean, identifying a local rank obstruction and proposing Fourier contraction before scalar coordinate extraction. | [PDF](rh_ipra_frontier/rh_ipra_frontier.pdf) · [TeX](rh_ipra_frontier/rh_ipra_frontier.tex) | 2026-12-14 07:36:06 |

## Determinant inequalities

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [Auditing the determinant branch in PRA](determinant_pra/README.md) | Examines the gap between eleven and ten loss units in the determinant estimate and identifies remaining primitive recursive arithmetic proof obligations. | [PDF](determinant_pra/determinant_pra_audit.pdf) · [TeX](determinant_pra/determinant_pra_audit.tex) | 2026-12-10 16:29:06 |
| [The selected-cutoff determinant inequality in iPRA](ipra_determinant_audit/README.md) | Audits a proposed step toward the Riemann hypothesis, isolating missing primitive-recursive bounds for projection denominators and heights. | [PDF](ipra_determinant_audit/report.pdf) · [TeX](ipra_determinant_audit/report.tex) | 2026-12-10 16:14:24 |

## Auxiliary quadratic twists

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [Choosing an auxiliary quadratic twist](effective_twist_choice/README.md) | Derives explicit analytic bounds for twist selection, specifies a rational certificate search and identifies remaining proof obligations in iPRA. | [PDF](effective_twist_choice/effective_twist_choice.pdf) · [TeX](effective_twist_choice/effective_twist_choice.tex) | 2026-12-10 16:22:09 |
| [Uniform margins for auxiliary twists](effective_twist_ipra/README.md) | Examines simultaneous lower bounds for twisted character families through theta mollifiers and rational Taylor tables in finite iPRA continuation. | [PDF](effective_twist_ipra/report.pdf) · [TeX](effective_twist_ipra/report.tex) | 2026-12-10 16:14:04 |

## Finite Landau continuation

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [Landau continuation and parameter dependencies](finite_landau_ipra/README.md) | Audits vertical truncation and normalized positive envelopes for conditional off-axis continuation in iPRA, with accompanying Lean sources and build records. | [PDF](finite_landau_ipra/finite_landau_ipra.pdf) · [TeX](finite_landau_ipra/finite_landau_ipra.tex) | 2026-12-10 16:40:35 |
| [Landau continuation on a finite strip grid](finite_landau_ipra_research/README.md) | Explores a conditional construction in iPRA using normalization at a real anchor, precision-independent truncation and rational arithmetic on a strip grid. | [PDF](finite_landau_ipra_research/report.pdf) · [TeX](finite_landau_ipra_research/report.tex) | 2026-12-10 16:14:35 |

## See also in other topics

- [Beyond the Riemann hypothesis for Dirichlet L-functions](../analytic/dirichlet-grh/beyond-dirichlet-grh/README.md) · [PDF](../analytic/dirichlet-grh/beyond-dirichlet-grh/article.pdf) · [TeX](../analytic/dirichlet-grh/beyond-dirichlet-grh/article.tex) · [Consequences of Dirichlet GRH](../analytic/dirichlet-grh/README.md)


## Related topics

[Periods, transcendence and zeta values](../periods/README.md) · [Set theory, computability and linear orders](../../logic-and-algebra/foundations/README.md)
