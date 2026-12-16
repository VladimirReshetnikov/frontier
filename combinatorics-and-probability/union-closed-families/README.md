# Union-closed families and Frankl’s conjecture

[Library](../../README.md) › [Combinatorics and probability](../README.md) · [Archive registry](../../REGISTRY.md)

Frankl’s conjecture asks whether a point occurs in at least half the sets in a finite union-closed family containing a nonempty set. These studies address restricted classes, sharper local bounds and partial results. Choose the hypothesis below to find the relevant papers.

**Reading order.** The three-omission criterion leads to five-type obstructions and then to the exact all-overlap theorem. For the local lemma approach, read joint laws, lopsided certificates, deletion, deletion-repair and occupancy corrections in that order. Several ZIPs were saved within milliseconds of each other.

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
| [Abundant elements outside nearly extremal triples](rare-triples/README.md) | A three-element member whose degrees barely exceed the four-ninths bound forces high frequency outside the triple. The paper also classifies equality at a specified excess. | [PDF](rare-triples/triples/rare_triples.pdf) · [TeX](rare-triples/triples/rare_triples.tex) · [Shared files](../../source-manifests/bundles/union_closed/README.md) | 2026-11-25 15:10:19 |
| [Point frequencies from structured and random generators](generator-frequencies/README.md) | Bounds how closely frequencies approach the generator-incidence ceiling and gives distributional laws for high frequencies in sparse random systems. | [PDF](generator-frequencies/generators/generator_frequencies.pdf) · [TeX](generator-frequencies/generators/generator_frequencies.tex) · [Shared files](../../source-manifests/bundles/union_closed/README.md) | 2026-11-25 15:10:19 |
| [Sharp thresholds for overlapping triples](union-closed-results/README.md) | Examines two triples sharing a pair, with threshold sizes depending on parity and whether the empty set is included. | [PDF](union-closed-results/union-closed.pdf) · [TeX](union-closed-results/union-closed.tex) | 2026-11-25 15:10:43 |
| [Prescribed subsets, deletions and translates](union_closed_abundance/README.md) | Derives local frequency bounds from nearly complete subsets and studies how deleting cube vertices or taking translates affects them. | [PDF](union_closed_abundance/union_closed_abundance.pdf) · [TeX](union_closed_abundance/union_closed_abundance.tex) | 2026-11-25 15:12:54 |
| [Sparse generator incidence graphs](sparse-incidences/README.md) | Proves Frankl’s half-frequency bound when the generator incidence graph has maximum average degree below 27/11. | [PDF](sparse-incidences/sparse_refined.pdf) · [TeX](sparse-incidences/sparse_refined.tex) · [Shared files](../../source-manifests/bundles/union_closed_structural_theorems/README.md) | 2026-11-25 18:24:48 |
| [Directed cycles and alternating matrix squares](alternating-squares/README.md) | Finds abundant vertices meeting each directed cycle under a condition on nonneighbors and applies the argument to alternating squares in binary matrices. | [PDF](alternating-squares/digraph.pdf) · [TeX](alternating-squares/digraph.tex) · [Shared files](../../source-manifests/bundles/union_closed_structural_theorems/README.md) | 2026-11-25 18:24:48 |
| [Abundance from side-exchanging symmetry](side-exchange-symmetry/README.md) | A four-vertex induced path starting at a leaf in a symmetric incidence graph forces a sharp three-fifths frequency bound. | [PDF](side-exchange-symmetry/symmetry.pdf) · [TeX](side-exchange-symmetry/symmetry.tex) · [Shared files](../../source-manifests/bundles/union_closed_structural_theorems/README.md) | 2026-11-25 18:24:48 |
| [Circuit surplus for complements of matroid flats](matroid-flats/README.md) | Gives an elementwise sharp surplus bound graded by flat rank. Integer-flow certificates handle prescribed graph edges at simplicial vertices through degree 35. | [PDF](matroid-flats/flats.pdf) · [TeX](matroid-flats/flats.tex) · [Shared files](../../source-manifests/bundles/union_closed_structural_theorems/README.md) | 2026-11-25 18:24:48 |
| [A prescribed edge in a union of graph edges](prescribed-edge/README.md) | Determines the sharp endpoint inclusion bound when the marked component has at least three vertices and the graph has bounded maximum degree. | [PDF](prescribed-edge/prescribed_edge.pdf) · [TeX](prescribed-edge/prescribed_edge.tex) · [Shared files](../../source-manifests/bundles/union_closed_three_results/README.md) | 2026-11-25 18:24:48 |
| [Five exceptional generators and a localized witness](private-generators/README.md) | Establishes the half-frequency bound for families with at most five generators lacking private elements and locates a witness using the exceptional incidence types. | [PDF](private-generators/private-generators.pdf) · [TeX](private-generators/private-generators.tex) · [Shared files](../../source-manifests/bundles/union_closed_three_results/README.md) | 2026-11-25 18:24:48 |
| [A 39 percent bound up to nine billion sets](nine-billion/README.md) | The recursive relative-entropy estimate supplies the starting point for the three-coordinate bound below. | [PDF](nine-billion/nine_billion.pdf) · [TeX](nine-billion/nine_billion.tex) · [Shared files](../../source-manifests/bundles/union_closed_three_results/README.md) | 2026-11-25 18:24:48 |
| [Sharp endpoint frequencies in unions of graph edges](edge-union-frequencies/README.md) | Determines the minimum possible frequency of the more frequent endpoint of a marked edge at bounded degree and describes the component attaining equality. | [PDF](edge-union-frequencies/graph.pdf) · [TeX](edge-union-frequencies/graph.tex) · [Shared files](../../source-manifests/bundles/marked_abundance/README.md) | 2026-11-25 18:24:48 |
| [Deletion costs for low frequencies on the Boolean cube](deletion-costs/README.md) | Counts how many sets must be deleted from the cube to force every point of a three- or four-element member below half by a prescribed shortfall. | [PDF](deletion-costs/local.pdf) · [TeX](deletion-costs/local.tex) · [Shared files](../../source-manifests/bundles/marked_abundance/README.md) | 2026-11-25 18:24:48 |
| [Common abundance witnesses for translates](translate-witnesses/README.md) | A weighting of the exceptional core yields a common abundance certificate when all but at most five generators have private elements. | [PDF](translate-witnesses/tagged.pdf) · [TeX](translate-witnesses/tagged.tex) · [Shared files](../../source-manifests/bundles/marked_abundance/README.md) | 2026-11-25 18:24:48 |

## Entropy, extremizers and ranked frequencies

For the largest finite range established here, read [A three-coordinate entropy bound through twenty billion sets](nine-billion/three_coordinate.pdf) · [TeX](nine-billion/three_coordinate.tex) · [Rational certificate](nine-billion/check_entropy.py). The [nine-billion proof](nine-billion/nine_billion.pdf) supplies the starting estimates. These bounds force a point of frequency strictly above 39 percent.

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
| [Unions of projective lines](projective-line-unions/README.md) | Counts distinct unions of lines in projective planes of square order and estimates the probability of missing a specified point. | [PDF](projective-line-unions/line_unions.pdf) · [TeX](projective-line-unions/line_unions.tex) · [Shared files](../../source-manifests/bundles/union_closed_abundance_theorems/README.md) | 2026-11-25 16:06:59 |
| [Abundance outside triples and in complete blocks](local-abundance/README.md) | Bounds the number of frequent elements outside a nearly extremal triple and uses fractional covers by complete uniform configurations to constrain mean set size. | [PDF](local-abundance/local_abundance.pdf) · [TeX](local-abundance/local_abundance.tex) · [Shared files](../../source-manifests/bundles/union_closed_abundance_theorems/README.md) | 2026-11-25 16:06:59 |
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
| [Exact obstruction sizes, sharp deficits and recognition](union_closed_exact_obstruction_theorems_2026-11-25/README.md) | At overlap t ≥ 2 the worst-case shortest obstruction has t auxiliary types. Trace weights and Helly bounds refine the test. General recognition is coNP-complete, with an exact algorithm parameterized by overlap and the number of essential exterior constraints. | [PDF](union_closed_exact_obstruction_theorems_2026-11-25/paper.pdf) · [TeX](union_closed_exact_obstruction_theorems_2026-11-25/paper.tex) | 2026-11-25 19:22:30 |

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

See the [comparative review](../REVIEW.md) for the distinction between pointwise bounds and common certificates.\n\n## Related topics

[Probability and statistical information](../probability/README.md) · [Combinatorial coefficient calculus](../coefficient-calculus/README.md) · [Graph algorithms and exact counting](../../complexity-theory/counting/graph-algorithms/README.md)
