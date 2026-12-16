# Source notes

Consulted December 13, 2026. The proof of the new reductions appears in the accompanying paper. The identifiers below locate the exact external interfaces and the comparison result.

## The question and the benchmark

- [After ETH: Foundations of Subexponential Parameterized Algorithms](https://arxiv.org/pdf/2612.03668v1), by Kundu, Panolan, Saurabh, Xue and Zehavi. Theorem 6.13 and the first question under “Open questions” on printed page 78 give the comparison for fixed rank d. Their benchmark is stated under a quantitative decision SAT assumption. The accompanying manuscript reaches the requested numerical exponent using more information from recent SAT proofs.
- [After ETH: Canonical Sparsification for Set Packing and Covering](https://arxiv.org/abs/2612.10660) also discusses the d-Hitting Set comparison in its introduction. Set Packing selects input sets and has different sparsification requirements.
- [Subexponential Weighted Counting and Exact Optimisation](https://hexagonmath.org/2610.00594v1) includes sparse Max-SAT and Max-Cut. The present paper bounds the number of failed constraints and allows arbitrary density. It does not address all parameter regimes.
- [Probabilistic Polynomials and Hamming Nearest Neighbors](https://arxiv.org/abs/1507.05106) is background on polynomial treatments of thresholds.

## Computational inputs

- The [ProveIt web index](https://github.com/VladimirReshetnikov/ProveIt/tree/main/docs/theorems/web) describes the two projects. The [A3 entry](https://github.com/VladimirReshetnikov/ProveIt/blob/main/docs/theorems/web/anthropic/theoretical-computer-science/k-cnf-counting-and-eth/statements.md) describes the SAT theorem.
- OpenAI, [quantitative-reduction.tex](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex), Git blob 80389ac39d987133b71b2ddc2593e6fcdd99871a. The theorem labelled thm:tensor-contraction is used with truncation length one. The same file gives the prior incidence compression argument. The [Lean scope note](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/378.md) states a separate SAT guarantee.
- Claude, Anthropic, [paper](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/eth/paper.pdf) and [PaperIndex.lean](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/eth/proof/PaperIndex.lean), index Git blob feb17e702ea525781ea3bb4755c3a9d5223e79b5. Theorem A(b) and the entries for B and D(b) supply the alternative integer clique interface. The time calculation allows a polynomial factor in the counted operations.
- [Weighted Steiner Tree in Subexponential Time](https://arxiv.org/abs/2612.02338), Hajiaghayi and Mittal, Hypothesis 5.1 and Fact 5.3, records the quantitative parameters for that interface.

## Supplied research material

The supplied catalog of complexity results provided context for the literature search. The tour-cost manuscript motivated the extension-ring projection. The manuscripts on feedback sets and long paths suggested the alternative site-balancing argument. The supplied projected sampling paper concerns a different direction. No external source files are bundled.

The source check covers statements and comparisons. No external proof assistant build or comprehensive priority review is claimed.

