# Sources and verification boundaries

The baseline and source check are as of December 12, 2026. The linked theorem statements supply the computational inputs. Their proof assistant projects were not rebuilt during this work. No third-party source code is redistributed.

## Repository sources

The [ProveIt web index](https://github.com/VladimirReshetnikov/ProveIt/tree/main/docs/theorems/web) identifies the two revisions used below. The [A3 summary](https://github.com/VladimirReshetnikov/ProveIt/blob/main/docs/theorems/web/anthropic/theoretical-computer-science/k-cnf-counting-and-eth/statements.md) distinguishes the main SAT results from intermediate contraction theorems.

- OpenAI [quantitative-reduction.tex](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex), Git blob `80389ac39d987133b71b2ddc2593e6fcdd99871a`. Use the theorem labelled `thm:tensor-contraction` with truncation length one. This allows explicit tables over integers modulo a power of two. The maximum degree condition is material to the proof.
- [Contraction proof](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex) and [family 378 scope](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/378.md). The formalization scope describes SAT. It does not by itself justify assigning formal status to the contraction input used here.
- Anthropic [eth/proof/PaperIndex.lean](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/eth/proof/PaperIndex.lean), Git blob `feb17e702ea525781ea3bb4755c3a9d5223e79b5`. Look for `PaperIndex.cliquesOfAllLevelsInCountedOperations`, the pieces in Theorem B, and the entries for Theorem D(b). The [paper](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/eth/paper.pdf) gives the algorithm. The second derivation permits polynomial overhead in the counted operations and table size. The numerical parameters are also stated in [Hajiaghayi and Mittal](https://arxiv.org/abs/2612.02338v2), Section 5, Fact 5.3.

## Closest comparisons and credited ideas

- [Ajaykrishnan E S, Lokshtanov, Saurabh and Xue](https://arxiv.org/abs/2612.13406), Sections 4 to 7. Their December 8 manuscript is the immediate starting point. It gives the structural decomposition, exterior matching queries, short excursions, clustering, sparsity of reports and a randomized bound. The layer-by-layer charging, grouping of overloaded clusters and signed test on retained pairings are the proposed improvements. See also the [directed Hamiltonicity paper](https://arxiv.org/abs/2612.06420) for the frequency argument.
- [Koana and Kumabe](https://arxiv.org/abs/2612.10657) and Section 8 of the preceding path paper explain the directed parameterized barrier.
- [Bodlaender, Cygan, Kratsch and Nederlof](https://arxiv.org/abs/1211.1505) give rank-based connectivity methods. The paper includes the cut-vector argument and combines it with exterior products over the same field.
- The supplied manuscript *Listing the distinct costs of Hamiltonian tours* motivates handling signs by cell counts and the second contraction route. The supplied *A Catalog of Important Asymptotic Complexity Results on Hexagon* provides background on the different bounds and models.
- [Finding Detours Is Fixed-Parameter Tractable](https://doi.org/10.1137/17M1148566), [Detours in Directed Graphs](https://doi.org/10.1016/j.jcss.2023.05.001) and [Faster Detours in Undirected Graphs](https://arxiv.org/abs/2307.01781) explain the distance-layer and linkage approaches. The paper's threshold reduction is given in Section 10. It invokes the fixed undirected disjoint paths theorem of [Robertson and Seymour](https://www.sciencedirect.com/science/article/pii/S0095895685710064).

The comparison is with the located literature. No exhaustive priority determination is implied.
