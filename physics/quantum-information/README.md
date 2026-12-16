# Quantum correlations and bosonic channels

[Up one level](../README.md) · [Library](../../README.md) · [Source dates](../../REGISTRY.md)

How much correlation can a quantum operation remove, and how much communication survives a noisy environment? Distinguish routing between copies, mixing optical ports and transmitting through a bath.

**Reading order.** Start with the copy-cost paper for the weighted donor identity. Then compare the Gaussian entropy windows of biased recombination with the rare-branch entanglement threshold. For communication, choose passive bosonic mixers for independent ports or the qubit-bath paper for correlated noise.

## Papers

| Paper and guide | Problem and result | Files | Source date (Pacific) |
| --- | --- | --- | --- |
| [Minimax entropy in passive bosonic networks](minimax_bosonic_networks_2026-12-01/README.md) | Under the entropy photon-number inequality, thermal product inputs minimize all output marginal entropies for independent ports. A Fourier mixer maximizes guaranteed correlation, with an aggregate calibration gap of order at least 1/m for m > 2 ports when four does not divide m. Hadamard truncations give matching order along two infinite sequences. | [PDF](minimax_bosonic_networks_2026-12-01/minimax_bosonic_networks.pdf) · [TeX](minimax_bosonic_networks_2026-12-01/minimax_bosonic_networks.tex) | 2026-12-01 |
| [Three entropy scales in biased quantum recombination](biased-recombination/README.md) | Weighted donor identities yield a Gaussian transition at log n divided by donor entropy. Two further windows describe the support and collision regimes, with a separate crossover as donor bias vanishes. | [PDF](biased-recombination/paper.pdf) · [TeX](biased-recombination/paper.tex) · [Shared files](../../source-manifests/bundles/proved_extensions_rank_and_recombination/README.md) | 2026-12-01 |
| [The exact copy cost of quantum decorrelation](quantum_decorrelation_2026-11-28/README.md) | Among channels preserving each individual marginal, random routing minimizes the worst-case remaining total correlation. The paper treats pure inputs separately and derives the contraction coefficient for weighted donors. | [PDF](quantum_decorrelation_2026-11-28/paper.pdf) · [TeX](quantum_decorrelation_2026-11-28/paper.tex) | 2026-12-01 |
| [Entanglement thresholds in quantum recombination](quantum_recombination_phase_transition/README.md) | A rare-branch GHZ family separates entropy decay from loss of genuine multipartite entanglement. The paper derives an explicit phase boundary from balanced and one-site cuts, then compares it with the weighted donor entropy profile. | [PDF](quantum_recombination_phase_transition/paper.pdf) · [TeX](quantum_recombination_phase_transition/paper.tex) | 2026-12-01 |
| [Classical capacity through correlated thermal qubit baths](correlated-baths/README.md) | Under the additive capacity theorem for generalized amplitude damping, sublinear total-correlation budgets preserve independent-bath capacity. A positive limiting upper correlation density can lower worst-case capacity to a temperature-independent value. | [PDF](correlated-baths/correlated_baths.pdf) · [TeX](correlated-baths/correlated_baths.tex) · [Shared files](../../source-manifests/bundles/reconstruction_and_bath_research_2026-12-01/README.md) | 2026-12-01 |


## Papers filed elsewhere

- [Study 283 · Exact message cost of matching channels](../../complexity-theory/algebra-and-transforms/quantum-computation/matching_channel_research/README.md) · [PDF](../../complexity-theory/algebra-and-transforms/quantum-computation/matching_channel_research/paper.pdf) · [TeX](../../complexity-theory/algebra-and-transforms/quantum-computation/matching_channel_research/paper.tex) · [Quantum simulation and observables](../../complexity-theory/algebra-and-transforms/quantum-computation/README.md)
- [Six conditional transfers from Ising ground states to operator algebras](../../combinatorics-and-probability/spin-systems/crossfield_consequences_2026-12-01/README.md) · [PDF](../../combinatorics-and-probability/spin-systems/crossfield_consequences_2026-12-01/paper.pdf) · [TeX](../../combinatorics-and-probability/spin-systems/crossfield_consequences_2026-12-01/paper.tex) · [Ising models and sampling barriers](../../combinatorics-and-probability/spin-systems/README.md)

## See also in other topics

- [Quantum codes from quadratic residues of small primes](../prime-quantum-codes/prime-graph-states/README.md) · [PDF](../prime-quantum-codes/prime-graph-states/prime_graph_states.pdf) · [TeX](../prime-quantum-codes/prime-graph-states/prime_graph_states.tex) · [Shared files](../../source-manifests/bundles/first_differing_prime_and_companion_theorems/README.md) · [Quantum codes from quadratic residues](../prime-quantum-codes/README.md)


## Related topics

[Quantum simulation and observables](../../complexity-theory/algebra-and-transforms/quantum-computation/README.md) · [Information inequalities and experimental design](../../combinatorics-and-probability/statistical-information/README.md) · [Gaussian, optical and local inference](../../complexity-theory/hardness-and-inference/inference-hardness/README.md)
