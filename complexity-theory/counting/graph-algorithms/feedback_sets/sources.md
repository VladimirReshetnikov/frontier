# Sources and verification boundaries

The references below record the statements used in the manuscript and the comparisons reviewed on December 12, 2026. No external proof-assistant build or independent verification of the imported algorithms is claimed.

## Repository inputs

- [ProveIt theorem catalog](https://github.com/VladimirReshetnikov/ProveIt/tree/main/docs/theorems/web) and its [A3 statements](https://github.com/VladimirReshetnikov/ProveIt/blob/main/docs/theorems/web/anthropic/theoretical-computer-science/k-cnf-counting-and-eth/statements.md) and [OpenAI family 378](https://github.com/VladimirReshetnikov/ProveIt/blob/main/docs/theorems/web/openai/theoretical-computer-science/378-disproof-of-the-exponential-time/README.md). These identify the results and their scope.
- [OpenAI contraction theorem](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex), Git blob 80389ac39d987133b71b2ddc2593e6fcdd99871a. Use the scalar case of thm:tensor-contraction with length one. The proof file is [quantitative-contraction.tex](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex). The [formalization scope](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/378.md) describes counting SAT. The polynomial-space conclusion here invokes the stronger manuscript interface directly.
- [Anthropic proof index](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/eth/proof/PaperIndex.lean), Git blob feb17e702ea525781ea3bb4755c3a9d5223e79b5. The entry PaperIndex.cliquesOfAllLevelsInCountedOperations explains Theorem A(b). Combine it with the pieces in Theorem B and the rate in Theorem D(b) of the [paper](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/eth/paper.pdf). [MainResults.lean](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/eth/MainResults.lean) describes the main SAT statements. The clique route is a separate input and allows polynomial cost for simulating counted operations.
- [Hajiaghayi and Mittal](https://arxiv.org/abs/2612.02338v2), Sections 5 and 7, especially Fact 5.3, give the numerical parameters of the clique input and use local sign methods for Steiner tree. The manuscript includes a fresh proof of the network balancing and precision steps needed here.

## Comparisons and earlier techniques

- [Kundu, Panolan, Saurabh, Xue and Zehavi](https://arxiv.org/abs/2612.03668), Theorem 1.6 and the concluding discussion about counting. This is the motivation for counting original solutions as a function of the budget.
- [Wu and Wang](https://arxiv.org/abs/2611.02548) treat all-size counting in the number of vertices. [Caracciolo et al.](https://doi.org/10.1103/PhysRevLett.93.080601) give the classical unrooted-forest expansion. The manuscript proves the signed orientation version it uses directly.
- [Jansen and van der Steenhoven](https://arxiv.org/abs/2310.04303) give a kernelization for the number of minimum feedback vertex sets.
- [Bafna, Berman and Fujito](https://doi.org/10.1137/S0895480196305124) give the approximation supplying the initial set X.
- [Rosser and Schoenfeld](https://doi.org/10.1215/ijm/1255631807) supply the elementary prime growth bound used in the bit-complexity argument.

The user-supplied Hexagon catalog and manuscripts on tour spectra, long paths and projected sampling were read as background. The use of incidence signs and integer clique balancing owes a particular debt to the tour and path papers. The new label argument, link reduction and local weighted elimination are presented independently. No priority certification or formal verification is implied. No source files of other authors are bundled.

