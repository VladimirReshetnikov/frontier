# Source notes

The manuscript states two external algorithmic inputs in Section 2. Both are used at the quantitative strengths stated in the written proofs. No formal development has been rebuilt for this work.

## Primary proof dependencies

The following links use the OpenAI math revision 3344da59991ed94f9ba711217b29c1d760badfa6.

- [Full source](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/main_full_version.tex), blob `f7af85e623b58e0ca9f4b9416916d442defa963a`. Input 2.1 uses `lem:sparsify`. Section 3 adapts the ideas in `lem:sparse-checks` and `lem:greedy-hashes` to an implicit family and to a prime field. The proof of this adaptation is included.
- [Quantitative reduction](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex), blob `80389ac39d987133b71b2ddc2593e6fcdd99871a`. Input 2.2 is the scalar case of `thm:tensor-contraction`. The graph and local-entry bounds in Section 6 are chosen to meet that precise interface.
- [Quantitative contraction proof](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex), blob `51ba54efc29f51bbc0426f848003030da484f354`.
- [Lean scope note](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/378.md). The scope note distinguishes the formal fixed-width counting guarantee from the rates stated in the manuscript.

## Context and comparisons

- [Anthropic paper index](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/eth/proof/PaperIndex.lean) and the [ProveIt theorem catalog](https://github.com/VladimirReshetnikov/ProveIt/tree/main/docs/theorems/web) provide context on the parallel SAT developments.
- [Impagliazzo, Matthews and Paturi](https://arxiv.org/abs/1107.3127) give a restriction-based algorithm for shallow circuits.
- [Li, Proposition 6.1](https://hexagonmath.org/2610.00613v2) addresses arbitrary widths with a linear clause count. [Kundu et al., Theorem 9.1](https://arxiv.org/abs/2612.03668) gives a Set Cover count parameterized by the sum of the two side sizes.
- [Nguyen](https://hexagonmath.org/2611.00004v1) gives a domain-uniform bound at bounded maximum degree. Here the interaction graph can be complete, at an additional cost in the domain size.
- The supplied paper on sparse outputs is the source of the interval method in Section 9. The preceding paper on structured matrices motivates the grouped encoding and precision discussion. The needed arguments are included here.

The comparison is limited to works located by 13 December 2026. It cannot certify priority. The qualitative failure of ETH and a faster integer multiplication algorithm alone would not supply the two quantitative inputs used in this paper.
