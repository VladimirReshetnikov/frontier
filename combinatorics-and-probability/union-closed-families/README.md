# Union-closed families and Frankl’s conjecture

[Library](../../README.md) › [Combinatorics and probability](../README.md) · [Archive registry](../../REGISTRY.md)

Frankl’s conjecture asks whether a point occurs in at least half the sets in a finite union-closed family containing a nonempty set. These studies address restricted classes, sharper local bounds and partial results. Choose the hypothesis below to find the relevant papers.

**Reading order.** The three-omission criterion leads to five-type obstructions and then to two parallel all-overlap studies. For the local lemma approach, read joint laws, lopsided certificates, deletion, deletion-repair and occupancy corrections in that order. Several ZIPs were saved within milliseconds of each other.

The tables below follow the subject matter. ZIP modification times are in Pacific time. See the [registry](../../REGISTRY.md) for exact chronological order.

**Jump to a section**

- [Surveys, collections and first local examples](#surveys-collections-and-first-local-examples)
- [Entropy, extremizers and ranked frequencies](#entropy-extremizers-and-ranked-frequencies)
- [Regular generators, linear systems and high girth](#regular-generators-linear-systems-and-high-girth)
- [Local structure, substitutions and exterior interfaces](#local-structure-substitutions-and-exterior-interfaces)
- [Marked types, omissions and obstructions](#marked-types-omissions-and-obstructions)
- [Lopsided, deletion and repair certificates](#lopsided-deletion-and-repair-certificates)
- [Oriented cycles, transversals and uniform layers](#oriented-cycles-transversals-and-uniform-layers)

## Surveys, collections and first local examples

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [Nearly extremal triples and structured generators](union_closed/README.md) | Two papers study abundant elements outside a rare triple and frequency bounds for points occurring in a prescribed number of generators. | [Triples PDF](union_closed/triples/rare_triples.pdf) / [Triples TeX](union_closed/triples/rare_triples.tex) · [Generators PDF](union_closed/generators/generator_frequencies.pdf) / [Generators TeX](union_closed/generators/generator_frequencies.tex) | 2026-11-25 15:10:19 |
| [Sharp thresholds for overlapping triples](union-closed-results/README.md) | Examines two triples sharing a pair, with threshold sizes depending on parity and whether the empty set is included. | [PDF](union-closed-results/union-closed.pdf) · [TeX](union-closed-results/union-closed.tex) | 2026-11-25 15:10:43 |
| [Prescribed subsets, deletions and translates](union_closed_abundance/README.md) | Derives local frequency bounds from nearly complete subsets and studies how deleting cube vertices or taking translates affects them. | [PDF](union_closed_abundance/union_closed_abundance.pdf) · [TeX](union_closed_abundance/union_closed_abundance.tex) | 2026-11-25 15:12:54 |
| [Four structural approaches to abundance](union_closed_structural_theorems/README.md) | A collection on sparse incidences, directed cycles and binary matrices, flats and symmetry, with separate proofs and finite checks. | [PDF](union_closed_structural_theorems/collection.pdf) · [TeX](union_closed_structural_theorems/collection.tex) | 2026-11-25 18:24:48 |
| [Edges, private generators and a finite entropy bound](union_closed_three_results/README.md) | Studies prescribed graph edges and five exceptional generators, with a supplementary 39 percent estimate for families of up to nine billion members. | [Entropy PDF](union_closed_three_results/entropy/nine_billion.pdf) / [Entropy TeX](union_closed_three_results/entropy/nine_billion.tex) · [Graph PDF](union_closed_three_results/prescribed_edge.pdf) / [Graph TeX](union_closed_three_results/prescribed_edge.tex) · [Private generators PDF](union_closed_three_results/private-generators.pdf) / [Private generators TeX](union_closed_three_results/private-generators.tex) | 2026-11-25 18:24:48 |
| [Marked edges, deletion costs and translates](marked_abundance/README.md) | Three papers treat endpoint frequencies in graphs, deletion costs in Boolean cubes and common abundance witnesses for five exceptional generators. | [Graph PDF](marked_abundance/graph/graph.pdf) / [Graph TeX](marked_abundance/graph/graph.tex) · [Deletion PDF](marked_abundance/local/local.pdf) / [Deletion TeX](marked_abundance/local/local.tex) · [Translates PDF](marked_abundance/tagged/tagged.pdf) / [Translates TeX](marked_abundance/tagged/tagged.tex) | 2026-11-25 18:24:48 |

## Entropy, extremizers and ranked frequencies

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [Finite entropy bounds away from chains](union_closed_refinements/README.md) | Uses the distribution of union representations to study families outside the chain extremizer and families with approximate closure. | [PDF](union_closed_refinements/union_closed_refinements.pdf) · [TeX](union_closed_refinements/union_closed_refinements.tex) | 2026-11-25 15:29:57 |
| [The second entropy extremum](union_closed_entropy_2026_11_25/README.md) | Examines extremizers for two independent unions and the logarithmic correction to abundance at finite family sizes. | [PDF](union_closed_entropy_2026_11_25/union_closed_entropy.pdf) · [TeX](union_closed_entropy_2026_11_25/union_closed_entropy.tex) | 2026-11-25 15:30:15 |
| [Entropy of repeated unions](union_closed_entropy/README.md) | Uses majorization of the union multiplicity vector for multiple samples to study the role of inclusion chains and approximate closure. | [PDF](union_closed_entropy/union_closed_entropy.pdf) · [TeX](union_closed_entropy/union_closed_entropy.tex) | 2026-11-25 15:30:36 |
| [Entropy stability and frequency thresholds](union_closed_frequency_bounds/README.md) | Combines a finite 39 percent bound, stability near chains, overlapping triples and abundance questions in graph-generated families. | [PDF](union_closed_frequency_bounds/union_closed.pdf) · [TeX](union_closed_frequency_bounds/union_closed.tex) | 2026-11-25 16:06:59 |
| [Ranked frequencies and finite-size bounds](union_closed_advances/README.md) | Studies the kth most frequent element and how many points exceed a given threshold using profile inequalities and entropy estimates. | [PDF](union_closed_advances/union_closed_advances.pdf) · [TeX](union_closed_advances/union_closed_advances.tex) | 2026-11-25 18:24:48 |
| [Trace-sensitive union multiplicities](union_closed_trace_entropy_2026-11-25/README.md) | Refines majorization estimates for repeated independent unions by retaining the trace information lost in a size-only count. | [PDF](union_closed_trace_entropy_2026-11-25/paper.pdf) · [TeX](union_closed_trace_entropy_2026-11-25/paper.tex) | 2026-11-25 18:24:48 |
| [Rank transport and the third entropy extremum](union_closed_rank_transport_2026-11-25/README.md) | Uses layers of the inclusion order to refine the principal-filter entropy bound and investigate the third extremal value. | [PDF](union_closed_rank_transport_2026-11-25/paper.pdf) · [TeX](union_closed_rank_transport_2026-11-25/paper.tex) | 2026-11-25 18:24:48 |
| [Antichain shadows and entropy envelopes](union_closed_antichain_shadows_2026-11-25/README.md) | Relates the number of nonminimal members and the size of a strict upper shadow to a half-frequency criterion. | [PDF](union_closed_antichain_shadows_2026-11-25/paper.pdf) · [TeX](union_closed_antichain_shadows_2026-11-25/paper.tex) | 2026-11-25 18:37:21 |

## Regular generators, linear systems and high girth

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [Abundance for linear generator systems](union-closed-abundance/README.md) | Studies high-degree linear systems, corrections to half frequency and conditions under which local degree maxima are abundant. | [PDF](union-closed-abundance/abundance.pdf) · [TeX](union-closed-abundance/abundance.tex) | 2026-11-25 16:06:59 |
| [Unions of projective lines and local abundance](union_closed_abundance_theorems/README.md) | Pairs an incidence calculation in projective planes of square order with a study of frequent elements forced by nearly extremal triples. | [Line unions PDF](union_closed_abundance_theorems/line_unions.pdf) / [Line unions TeX](union_closed_abundance_theorems/line_unions.tex) · [Local abundance PDF](union_closed_abundance_theorems/local_abundance.pdf) / [Local abundance TeX](union_closed_abundance_theorems/local_abundance.tex) | 2026-11-25 16:06:59 |
| [Regular generators and iterated union entropy](union_closed_extensions_2026-11-25/README.md) | Treats regular systems without short incidence cycles and compares entropy bounds for repeated independent unions. | [PDF](union_closed_extensions_2026-11-25/union_closed_extensions.pdf) · [TeX](union_closed_extensions_2026-11-25/union_closed_extensions.tex) | 2026-11-25 16:23:16 |
| [Joint laws of distinct unions](union_closed_joint_laws/README.md) | Studies concentration, local dependencies and Gaussian fluctuations under uniform sampling of distinct unions in regular linear systems. | [PDF](union_closed_joint_laws/paper.pdf) · [TeX](union_closed_joint_laws/paper.tex) | 2026-11-25 16:23:16 |
| [Pointwise abundance at high girth](union_closed_local_abundance/README.md) | Uses certificates for systems of triples and quadruples to study local conditioning, stochastic domination and frequencies above one half. | [PDF](union_closed_local_abundance/paper.pdf) · [TeX](union_closed_local_abundance/paper.tex) | 2026-11-25 18:24:48 |
| [Degree-four certificates and incidence corrections](union_closed_partial_theorems/README.md) | Combines exact high-girth tree estimates for four-element generators with incidence corrections for regular linear systems. | [PDF](union_closed_partial_theorems/paper.pdf) · [TeX](union_closed_partial_theorems/paper.tex) | 2026-11-25 18:24:48 |

## Local structure, substitutions and exterior interfaces

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [Near-extremal local patterns and outside elements](union_closed_extensions_local/README.md) | Uses the six five-element subsets of a six-set to investigate how an almost minimal local frequency forces abundance elsewhere. | [PDF](union_closed_extensions_local/union_closed_extensions.pdf) · [TeX](union_closed_extensions_local/union_closed_extensions.tex) | 2026-11-25 16:23:16 |
| [Substitution of local hypergraphs](union_closed_substitution/README.md) | Factors frequencies and conditional distributions when every vertex of a base hypergraph is replaced by a local hypergraph. | [PDF](union_closed_substitution/paper.pdf) · [TeX](union_closed_substitution/paper.tex) | 2026-11-25 18:24:48 |
| [Defective generator substitutions](union_closed_defective_substitution/README.md) | Investigates half-frequency guarantees when some replacements in a block of the dual support hypergraph are missing. | [PDF](union_closed_defective_substitution/paper.pdf) · [TeX](union_closed_defective_substitution/paper.tex) | 2026-11-25 18:37:21 |
| [Redundant incidence cores](union_closed_redundant_core/README.md) | Examines how resilience to deleting generator indices affects sharp local thresholds when all incidence types of a fixed size are present. | [PDF](union_closed_redundant_core/paper.pdf) · [TeX](union_closed_redundant_core/paper.tex) | 2026-11-25 18:37:21 |
| [Separating signatures on generator cores](union_closed_signature_interfaces/README.md) | Uses signatures on subsets of a core to obtain marked-point frequency bounds that hold across external configurations. | [PDF](union_closed_signature_interfaces/paper.pdf) · [TeX](union_closed_signature_interfaces/paper.tex) | 2026-11-25 18:37:21 |
| [Flexible interfaces with exterior supports](union_closed_flexible_interfaces/README.md) | Studies a marked support whose crossing sets each contain one outside label and derives frequency guarantees under flexible attachment rules. | [PDF](union_closed_flexible_interfaces/paper.pdf) · [TeX](union_closed_flexible_interfaces/paper.tex) | 2026-11-25 19:22:30 |
| [Boundary incidence and proper traces](uc_join_profile/README.md) | Bounds the frequency of a designated point using proper traces on its generator core averaged over boundary incidence choices. | [PDF](uc_join_profile/paper.pdf) · [TeX](uc_join_profile/paper.tex) | 2026-11-25 19:22:30 |
| [Symmetric blocks with capped profiles](union_closed_capped_symmetry_2026-11-25/README.md) | Uses interchangeable blocks in a dual support hypergraph to derive stochastic domination, abundance thresholds and extremal examples. | [PDF](union_closed_capped_symmetry_2026-11-25/paper.pdf) · [TeX](union_closed_capped_symmetry_2026-11-25/paper.tex) | 2026-11-25 19:22:30 |
| [Exchange multiplicities and local repairs](union_closed_exchange_repair_2026-11-25/README.md) | Counts replacements of indices in uniform marked supports and relates multiple exchange choices to lower bounds on point frequencies. | [PDF](union_closed_exchange_repair_2026-11-25/paper.pdf) · [TeX](union_closed_exchange_repair_2026-11-25/paper.tex) | 2026-11-25 19:22:30 |

## Marked types, omissions and obstructions

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [Three omitted generators](union_closed_dense_core_2026-11-25/README.md) | Studies a common abundance witness when a point belongs to all but three exceptional generators lacking private elements. | [PDF](union_closed_dense_core_2026-11-25/paper.pdf) · [TeX](union_closed_dense_core_2026-11-25/paper.tex) | 2026-11-25 18:24:48 |
| [Five-type obstructions and four omissions](union_closed_five_type_obstructions_2026-11-25/README.md) | Studies marked pairs with three common labels and extends the search for robust abundance witnesses from three to four omissions. | [PDF](union_closed_five_type_obstructions_2026-11-25/paper.pdf) · [TeX](union_closed_five_type_obstructions_2026-11-25/paper.tex) | 2026-11-25 18:37:21 |
| [Linear obstruction sizes and Helly certificates](union_closed_exact_obstruction_theorems_2026-11-25/README.md) | Studies how overlap controls the number of auxiliary missing-generator types needed to detect failure of a marked-pair certificate. | [PDF](union_closed_exact_obstruction_theorems_2026-11-25/paper.pdf) · [TeX](union_closed_exact_obstruction_theorems_2026-11-25/paper.tex) | 2026-11-25 19:22:30 |
| [Trace obstructions at arbitrary overlap](union_closed_sharp_trace_obstructions_2026-11-25/README.md) | Analyzes minimal failures of a common certificate in translates, near-half bounds and the complexity of checking the trace condition. | [PDF](union_closed_sharp_trace_obstructions_2026-11-25/paper.pdf) · [TeX](union_closed_sharp_trace_obstructions_2026-11-25/paper.tex) | 2026-11-25 19:22:30 |

## Lopsided, deletion and repair certificates

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [Lopsided local certificates](uc_lopsided/README.md) | Uses Harris’s inequality to reduce the dependency graph in a local lemma for unsupported generator indices. | [PDF](uc_lopsided/paper.pdf) · [TeX](uc_lopsided/paper.tex) | 2026-11-25 18:37:21 |
| [Deletion certificates for linear systems](uc_deletion_certificates/README.md) | Refines the lopsided local lemma thresholds for regular linear systems through pointwise estimates on deletion events. | [PDF](uc_deletion_certificates/paper.pdf) · [TeX](uc_deletion_certificates/paper.tex) | 2026-11-25 19:22:30 |
| [Repairing a deleted trace](uc_deletion_repair/README.md) | Compares unions that contain a fixed anchor with traces obtained by partially deleting it, beyond the asymmetric local lemma bound. | [PDF](uc_deletion_repair/paper.pdf) · [TeX](uc_deletion_repair/paper.tex) | 2026-11-25 19:22:30 |
| [Occupancy corrections to deletion bounds](union_closed_occupancy/README.md) | Adds a second deletion estimate to control occupancy of affected vertices and refine pointwise abundance certificates. | [PDF](union_closed_occupancy/paper.pdf) · [TeX](union_closed_occupancy/paper.tex) | 2026-11-25 19:22:30 |
| [Clique covers and deletion messages](union_closed_clique_deletion_2026-11-25/README.md) | Develops a local lemma using the alternating independence polynomial and applies clique-cover recursions to deletion certificates. | [PDF](union_closed_clique_deletion_2026-11-25/paper.pdf) · [TeX](union_closed_clique_deletion_2026-11-25/paper.tex) | 2026-11-25 19:22:30 |

## Oriented cycles, transversals and uniform layers

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [Cycle certificates in oriented graphs](union_closed_cycle_certificates/README.md) | Studies vertex sets with both incoming and outgoing neighbors at every vertex, including orientations of complete multipartite graphs. | [PDF](union_closed_cycle_certificates/paper.pdf) · [TeX](union_closed_cycle_certificates/paper.tex) | 2026-11-25 18:24:48 |
| [Sharp transversal bounds for local abundance](union_closed_transversal/README.md) | Tracks members meeting a fixed set in a proper nonempty subset to derive integer obstructions to every point of that set being rare. | [PDF](union_closed_transversal/paper.pdf) · [TeX](union_closed_transversal/paper.tex) | 2026-11-25 19:22:30 |
| [Complete multipartite transversals](union_closed_transversal_flow_2026-11-25/README.md) | Uses a flow on the Boolean cube and counterexamples to bracket the local forcing threshold for equal-sized blocks. | [PDF](union_closed_transversal_flow_2026-11-25/paper.pdf) · [TeX](union_closed_transversal_flow_2026-11-25/paper.tex) | 2026-11-25 19:22:30 |
| [Complete uniform layers](union_closed_uniform_threshold/README.md) | Compares uniform layers that force abundance with those admitting rare extensions using downward-closed sets and rooted shadows. | [PDF](union_closed_uniform_threshold/uniform_threshold.pdf) · [TeX](union_closed_uniform_threshold/uniform_threshold.tex) | 2026-11-25 18:24:48 |

## Related topics

[Probability and statistical information](../probability/README.md) · [Combinatorial coefficient calculus](../coefficient-calculus/README.md) · [Graph algorithms and exact counting](../../complexity-theory/counting/graph-algorithms/README.md)
