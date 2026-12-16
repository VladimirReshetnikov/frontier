# Graph tensors and shared resources

[Complexity theory](../../README.md) · [Tensor rank and conversion](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Look here for graph and hypergraph tensors, odd-cycle packings, activation, permuted legs and amortization. Check whether several targets share the same source.

**Reading order.** Compare the graph coloring reduction with the subsequent result on permuting tensor legs. The hypergraph paper was supplied alongside the spectral-quantile study.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 165 | [Coloring gaps and graph tensor rank](proveit_graph_tensor_rank_hardness/README.md) | Bounds the rank deficit of triangle expansions by the three-coloring deficit, including a bounded-degree hardness construction. | [PDF](proveit_graph_tensor_rank_hardness/paper.pdf) · [TeX](proveit_graph_tensor_rank_hardness/paper.tex) |
| 166 | [Rank loss under permuting tensor legs](permuted_tensor_rank_research_2026-12-03/README.md) | Encodes hardness in the leg pairing of a predetermined tensor, while maximum bipartition rank remains multiplicative on the hard instances. | [PDF](permuted_tensor_rank_research_2026-12-03/paper.pdf) · [TeX](permuted_tensor_rank_research_2026-12-03/paper.tex) |
| 167 | [Activation and subrank on a common tree](tree_tensor_activation/README.md) | Gives exact finite-power extraction on trees, the activation threshold and a polynomial prefactor that controls catalytic extraction. | [PDF](tree_tensor_activation/paper.pdf) · [TeX](tree_tensor_activation/paper.tex) |
| 168 | [Amortization across graph tensor libraries](graph_tensor_amortization_research/README.md) | Locates the exponential savings threshold for randomly chosen graph tensor libraries and compares it with complete forest families. | [PDF](graph_tensor_amortization_research/paper.pdf) · [TeX](graph_tensor_amortization_research/paper.tex) |
| 169 | [Complete multipartite graph tensor ranks](multipartite_tensor_rank_research/README.md) | A mass formula computes the asymptotic rank exponent. Deciding whether a flattening attains it is weakly NP-complete on succinct inputs. | [PDF](multipartite_tensor_rank_research/paper.pdf) · [TeX](multipartite_tensor_rank_research/paper.tex) |
| 170 | [Hypergraph shares and minimal spectral prices](hypergraph-shares/README.md) | Uses hypergraph minimum cuts to compute an extraction rate and characterize the minimum simultaneous prices of shared labels. | [PDF](hypergraph-shares/paper.pdf) · [TeX](hypergraph-shares/paper.tex) · [Shared files](../../../source-manifests/bundles/proveit_boundary_and_capacity_2026-12-01/README.md) |
| 171 | [Rigidity of the odd-cycle packing bound](graph_tensor_rigidity/README.md) | Characterizes saturation by a balanced three-coloring and studies hardness when the excess over maximum cut tends to zero. | [PDF](graph_tensor_rigidity/paper.pdf) · [TeX](graph_tensor_rigidity/paper.tex) |

## Further results · 286

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 286 | [Critical faces in finite-copy tensor extraction](critical-tensor-faces/README.md) | Identifies the power-law loss in terminal wire extraction from graph tensor mixtures using the minimal active cut face. | [PDF](critical-tensor-faces/tensor/critical_faces.pdf) · [TeX](critical-tensor-faces/tensor/critical_faces.tex) · [Shared files](../../../source-manifests/bundles/proveit_research_2026-12-01/README.md) |

## Related topics

[Tensors, matrices and data movement](../rank-and-data-movement/README.md) · [Tensor network contraction](../networks/README.md) · [Tensor conversion rates and decision problems](../conversion/README.md) · [Coarsening and tensor spectra](../coarsening/README.md)
