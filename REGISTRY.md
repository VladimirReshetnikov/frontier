# Research archive registry

[Library](README.md) · [All subjects in chronological order, TSV](archives.tsv)

The registry indexes 478 sources in 471 research packages. Each row represents one ZIP, unpacked package folder or standalone PDF. Search for its exact name, a research term or a report title. The study link opens the current package guide. Several sources may contribute to a single paper. Topic headings open reading lists with links to the papers and their LaTeX sources.

Within each topic the rows run from oldest to newest by the supplied file or package folder modification time, captured before filing. Timestamps include the Pacific offset and all seven fractional digits. The [TSV](archives.tsv) also records UTC, the source Git tag, SHA-256, member count and destination.

A file timestamp can differ from the writing date. Reading notes distinguish documented continuations from parallel studies. The two versions of *Four sections of a convex body*, for instance, are separate entries under [enclosing tetrahedra](geometry/tetrahedra/README.md).

For unpacked folders the timestamp is the directory modification time. The [source manifests](source-manifests/README.md) record the original paths in the tagged snapshot, the individual file dates and hashes, and how to reproduce the folder digest. These dates can reflect extraction or copying. Use the topic notes for the mathematical reading order.

Standalone PDF entries link to both the original export and a reconstructed TeX source. The file count in the TSV is one for these entries. ZIP counts cover the original extracted members. The initial snapshot stores originals at its root. Later batches keep their originals under `incoming/` in the recorded Git tag.

## [Complexity theory and algorithms](complexity-theory/README.md)

[Computation and information](complexity-theory/computation-and-information/README.md) · [Algebra and transforms](complexity-theory/algebra-and-transforms/README.md) · [Matrix algorithms and functions](complexity-theory/matrices/README.md) · [Tensor rank and conversion](complexity-theory/tensors/README.md) · [Exact and approximate counting](complexity-theory/counting/README.md) · [Hardness and exact inference](complexity-theory/hardness-and-inference/README.md) · [Games and optimization](complexity-theory/games-and-optimization/README.md)

### [Computation and information](complexity-theory/computation-and-information/README.md)

#### [Boolean and arithmetic circuits](complexity-theory/computation-and-information/circuits/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:56.6565068-08:00 | `ai_theorem_consequences_2026-12-01` | [Clause-sensitive SAT and a circuit lower bound · Equal pairwise gcds and the sunflower base](complexity-theory/computation-and-information/circuits/ai_theorem_consequences_2026-12-01/README.md) |
| 2026-12-03 10:51:56.8379368-08:00 | `finite_characteristic_complexity_2026-12-02` | [Hitting sets in small characteristic](complexity-theory/computation-and-information/circuits/finite_characteristic_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:56.9275543-08:00 | `pit-from-permanent-hardness` | [Permanent hardness and black-box identity testing](complexity-theory/computation-and-information/circuits/pit-from-permanent-hardness/README.md) |
| 2026-12-03 10:51:58.6836176-08:00 | `expander_cut_research` | [Formal cut hardness on expanders](complexity-theory/computation-and-information/circuits/expander_cut_research/README.md) |
| 2026-12-03 10:51:58.8048428-08:00 | `markov_parallel_complexity` | [Parallel complexity of Markov returns](complexity-theory/computation-and-information/circuits/markov_parallel_complexity/README.md) |
| 2026-12-03 10:51:58.8953337-08:00 | `robust_border_complexity` | [Finite test sets for border hardness](complexity-theory/computation-and-information/circuits/robust_border_complexity/README.md) |
| 2026-12-03 10:51:58.9023348-08:00 | `row_code_complexity` | [Rowwise codes for noncommutative determinants](complexity-theory/computation-and-information/circuits/row_code_complexity/README.md) |
| 2026-12-14 13:58:45.6362006-08:00 | `boolean_arithmetic_network_coding.zip` | [Boolean arithmetic and undirected network coding](complexity-theory/computation-and-information/circuits/boolean_arithmetic_network_coding/README.md) |
| 2026-12-14 15:05:46.2496213-08:00 | `box_circuits.zip` | [Box sums on multidimensional grids](complexity-theory/computation-and-information/circuits/box_circuits/README.md) |
| 2026-12-14 16:54:32.2682343-08:00 | `sqrtlog_package.zip` | [Boolean circuits for multiplication and barrel shifting](complexity-theory/computation-and-information/circuits/sqrtlog_package/README.md) |
| 2026-12-14 19:50:02.6762146-08:00 | `boundary_spins.zip` | [Circuit complexity of Ising boundary spins](complexity-theory/computation-and-information/circuits/boundary_spins/README.md) |
| 2026-12-14 20:15:30.2704995-08:00 | `vandermonde.zip` | [Complexity of the square Vandermonde permanent](complexity-theory/computation-and-information/circuits/vandermonde/README.md) |

For identity testing, compare the permanent input in characteristic zero with the Hamiltonian-cycle input in small characteristic. The equal-gcd article shares a package with the circuit lower bound. Its main question is combinatorial.

#### [Counting and lower bounds for dense circuits](complexity-theory/computation-and-information/cnf-counting/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:56.6951464-08:00 | `ambiguity_gate_complexity` | [Existential gates with bounded ambiguity](complexity-theory/computation-and-information/cnf-counting/ambiguity_gate_complexity/README.md) |
| 2026-12-03 10:51:56.7914866-08:00 | `dense_cnf_gate_complexity` | [Counting circuits with dense CNF gates](complexity-theory/computation-and-information/cnf-counting/dense_cnf_gate_complexity/README.md) |
| 2026-12-03 10:51:56.8067942-08:00 | `dense_mixed_circuit_research` | [Dense mixed circuits with modular readouts](complexity-theory/computation-and-information/cnf-counting/dense_mixed_circuit_research/README.md) |
| 2026-12-03 10:51:56.8535261-08:00 | `finite_spectrum_circuit_bounds` | [Finite spectra in counting and quantum circuits](complexity-theory/computation-and-information/cnf-counting/finite_spectrum_circuit_bounds/README.md) |
| 2026-12-03 10:51:57.2531488-08:00 | `dense_counting_interactive_proofs_2026-12-02` | [Interactive proofs for dense model counting](complexity-theory/computation-and-information/cnf-counting/dense_counting_interactive_proofs_2026-12-02/README.md) |
| 2026-12-03 10:51:57.6414836-08:00 | `weighted_counting_transfer` | [Signed rational counting with dense hard clauses](complexity-theory/computation-and-information/cnf-counting/weighted_counting_transfer/README.md) |

The dense CNF reduction prices long clauses. Mixed gates, bounded ambiguity and finite spectra give different extensions. For contraction by incidence blocks see study 18.

#### [Automata, search and proof systems](complexity-theory/computation-and-information/models-and-reductions/README.md)

For sum-check see the transcript examples in Section 3 and the linear readout bounds in Section 5.

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:56.7471982-08:00 | `asymptotic_complexity_research_2026-12-02_2` | [Space for data-dependent random access · Exact smooth circuits on positive-measure sets · A parity law for tensor contraction](complexity-theory/computation-and-information/models-and-reductions/asymptotic_complexity_research_2026-12-02_2/README.md) |
| 2026-12-03 10:51:57.8670662-08:00 | `model_checking_tropical_shapley_apsp_2026-12-01` | [Model checking, tropical systems and shortest paths](complexity-theory/computation-and-information/models-and-reductions/model_checking_tropical_shapley_apsp_2026-12-01/README.md) |
| 2026-12-03 10:51:57.9580574-08:00 | `random_access_space_2026-12-02` | [Space simulation by paging random access](complexity-theory/computation-and-information/models-and-reductions/random_access_space_2026-12-02/README.md) |
| 2026-12-05 13:39:49.5791565-08:00 | `unitarity-and-sumcheck.zip` | [Two-qubit test of sum-check derandomization](complexity-theory/computation-and-information/models-and-reductions/unitarity_and_sumcheck/README.md) |
| 2026-12-05 13:40:47.9554269-08:00 | `unitarity_and_sumcheck.zip` | [Three-qubit tests of sum-check recurrences](complexity-theory/computation-and-information/models-and-reductions/unitarity_and_sumcheck/README.md) |
| 2026-12-14 16:53:08.5167492-08:00 | `tfnp_equilibria_oracle_lp.zip` | [Total search, Nash equilibria, and oracle optimization](complexity-theory/computation-and-information/models-and-reductions/tfnp_equilibria_oracle_lp/README.md) |
| 2026-12-14 17:38:55.0438402-08:00 | `automata_logspace_nc_pit.zip` | [Two-way automata and logspace identity testing](complexity-theory/computation-and-information/models-and-reductions/automata_logspace_nc_pit/README.md) |
| 2026-12-16 06:32:58.5998590-08:00 | `word_segmentation.zip` | [Two-way state costs of word segmentation](complexity-theory/computation-and-information/models-and-reductions/word_segmentation/README.md) |

Compare the serial replay and paging simulations. The word segmentation results in study 57 complement the fixed-alphabet simulation in study 31.

#### [Sign-rank of projective incidence](complexity-theory/computation-and-information/sign-rank/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:56.9495568-08:00 | `projective_signrank_2026-12-02` | [Sign-rank of projective incidence](complexity-theory/computation-and-information/sign-rank/projective_signrank_2026-12-02/README.md) |
| 2026-12-03 10:51:56.9788865-08:00 | `signrank_extension_fields_2026-12-02` | [Projective incidence over extension fields](complexity-theory/computation-and-information/sign-rank/signrank_extension_fields_2026-12-02/README.md) |

The extension-field paper explicitly builds on the projective-incidence paper and treats the exponent gap in even dimensions.

#### [Queries, testing and Boolean degree](complexity-theory/computation-and-information/query-complexity/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:56.7592008-08:00 | `coin_degree_research` | [Coin discrimination by exact real degree](complexity-theory/computation-and-information/query-complexity/coin_degree_research/README.md) |
| 2026-12-03 10:51:56.8875477-08:00 | `normalization_query_phase_diagram_2026-12-01` | [Query exponents for log-concave normalization](complexity-theory/computation-and-information/query-complexity/normalization_query_phase_diagram_2026-12-01/README.md) |
| 2026-12-03 10:51:56.9140871-08:00 | `ordered_matrix_testing` | [One-sided testing of ordered matrices](complexity-theory/computation-and-information/query-complexity/ordered_matrix_testing/README.md) |
| 2026-12-03 10:51:56.9645637-08:00 | `quantitative_fourier_degree_research` | [First-level Fourier sums at bounded degree](complexity-theory/computation-and-information/query-complexity/quantitative_fourier_degree_research/README.md) |
| 2026-12-03 12:39:35.9510136-08:00 | `ising_query_phase_transition_2026-12-03` | [Label queries for Ising sampling on trees](complexity-theory/computation-and-information/query-complexity/ising_query_phase_transition_2026-12-03/README.md) |

The coin paper uses qualitative violations of the square-root degree bound. The Fourier paper gives a quantitative two-parameter violation.

#### [Channel inference and population recovery](complexity-theory/computation-and-information/population-recovery/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:56.7743471-08:00 | `deletion_population_research` | [Grouped deletion traces and population recovery](complexity-theory/computation-and-information/population-recovery/deletion_population_research/README.md) |
| 2026-12-03 10:51:56.9944885-08:00 | `spectral_population_recovery_2026-12-02` | [Spectral trace for noisy product observations](complexity-theory/computation-and-information/population-recovery/spectral_population_recovery_2026-12-02/README.md) |
| 2026-12-03 12:39:35.9430009-08:00 | `binary_information_channels_2026-12-03` | [Information in a binary channel summary](complexity-theory/computation-and-information/population-recovery/binary_information_channels_2026-12-03/README.md) |
| 2026-12-03 12:50:20.2366398-08:00 | `inverse_fisher_population_recovery_2026-12-03` | [Inverse Fisher geometry of population recovery](complexity-theory/computation-and-information/population-recovery/inverse_fisher_population_recovery_2026-12-03/README.md) |
| 2026-12-03 12:50:20.2677845-08:00 | `noisy_channel_minimax_2026-12-03` | [Minimax learning through noisy channels](complexity-theory/computation-and-information/population-recovery/noisy_channel_minimax_2026-12-03/README.md) |

The grouped deletion model leads to the spectral-trace estimate for product channels. The inverse-Fisher and noisy-channel papers then obtain parallel high-accuracy refinements. Their accuracy ranges and examples differ.

### [Algebra and transforms](complexity-theory/algebra-and-transforms/README.md)

#### [Computational number theory and lattice algorithms](complexity-theory/algebra-and-transforms/computational-number-theory/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:55.7726609-08:00 | `deterministic_roots_2026-12-02` | [Batched nonresidue search for square and cube roots](complexity-theory/algebra-and-transforms/computational-number-theory/deterministic_roots_2026-12-02/README.md) |
| 2026-12-03 10:51:55.7861775-08:00 | `finite_fields_deterministic_2026-12-02` | [Building finite fields from prime-field factoring](complexity-theory/algebra-and-transforms/computational-number-theory/finite_fields_deterministic_2026-12-02/README.md) |
| 2026-12-03 10:51:55.8542512-08:00 | `gram_and_transport_research_2026-11-30` | [Integral Gram factors with prescribed codimension · Truncation in simultaneous Euclidean couplings](complexity-theory/algebra-and-transforms/computational-number-theory/gram_and_transport_research_2026-11-30/README.md) |
| 2026-12-03 10:51:55.8745649-08:00 | `integer_poly_factoring_2026-12-02` | [Recombining factors of integer polynomials](complexity-theory/algebra-and-transforms/computational-number-theory/integer_poly_factoring_2026-12-02/README.md) |
| 2026-12-03 10:51:55.9075743-08:00 | `integral_sums_of_squares_research` | [Integral sums of squares with unrestricted row count](complexity-theory/algebra-and-transforms/computational-number-theory/integral_sums_of_squares_research/README.md) |
| 2026-12-03 10:51:55.9326468-08:00 | `prime_pattern_complexity` | [Counting prime patterns and large prime factors](complexity-theory/algebra-and-transforms/computational-number-theory/prime_pattern_complexity/README.md) |
| 2026-12-15 18:48:55.4806472-08:00 | `post2026_algebraic_complexity_monograph.zip` | [Algebraic and number-theoretic complexity](complexity-theory/algebra-and-transforms/computational-number-theory/post2026_algebraic_complexity_monograph/README.md) |
| 2026-12-15 18:52:00.0312182-08:00 | `exact_lattice_count.zip` | [Exact lattice counts via dual characters](complexity-theory/algebra-and-transforms/computational-number-theory/exact_lattice_count/README.md) |

The integral Gram problem fixes the number of additional rows. The sums-of-squares paper allows unrestricted row count. The finite-field construction separates the cost of factoring over a prime field from the cost of constructing an extension.

#### [Discrete logarithms](complexity-theory/algebra-and-transforms/discrete-logarithms/README.md)

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-15 13:36:57.9316908-08:00 | `hexagon-source.zip` | [Discrete logarithms on elliptic curves](complexity-theory/algebra-and-transforms/discrete-logarithms/hexagon-source/README.md) |
| 2026-12-15 13:41:11.5974981-08:00 | `binary-logarithms-source.zip` | [Discrete logarithms in binary fields](complexity-theory/algebra-and-transforms/discrete-logarithms/binary-logarithms/README.md) |

#### [Algorithms for ordinal arithmetic](complexity-theory/algebra-and-transforms/ordinal-arithmetic/README.md)

The ordinal paper covers output sizes, indexed access and matrix batches. Its task index is on page 2.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-12 15:16:47.7295697-08:00 | `cnf_complexity.zip` | [Complexity of Cantor normal form arithmetic](complexity-theory/algebra-and-transforms/ordinal-arithmetic/ordinal_arithmetic/README.md) |
| 2026-12-12 15:51:49.8643944-08:00 | `ordinal_acceleration.zip` | [Fast multiplication and ordinal powers](complexity-theory/algebra-and-transforms/ordinal-arithmetic/ordinal_arithmetic/README.md) |
| 2026-12-12 16:34:21.6141659-08:00 | `ordinal_arithmetic.zip` | [Complexity of ordinal arithmetic below ε₀](complexity-theory/algebra-and-transforms/ordinal-arithmetic/ordinal_arithmetic/README.md) |

#### [Fourier algorithms and convolution](complexity-theory/algebra-and-transforms/fourier-algorithms/README.md)

For unrestricted batches see the [group transform paper](complexity-theory/algebra-and-transforms/fourier-algorithms/complexity_results/README.md). For the Bruhat construction see [rank-one groups](complexity-theory/algebra-and-transforms/fourier-algorithms/fourier_extensions/README.md).

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:56.4260278-08:00 | `proveit_complexity_2026-12-02` | [A return probability on binary Heisenberg groups · Exact quadratic regularization paths](complexity-theory/algebra-and-transforms/fourier-algorithms/proveit_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:57.8318402-08:00 | `gaussian_convolution_latency` | [Exact Gaussian convolution with bounded delay](complexity-theory/algebra-and-transforms/fourier-algorithms/gaussian_convolution_latency/README.md) |
| 2026-12-03 10:51:58.4550657-08:00 | `characteristic_convolution` | [Characteristic gaps in nonabelian convolution](complexity-theory/algebra-and-transforms/fourier-algorithms/characteristic_convolution/README.md) |
| 2026-12-03 10:51:58.4834694-08:00 | `hidden_complexity_2026-12-02` | [Hidden returns, star comparisons and twisted convolution](complexity-theory/algebra-and-transforms/fourier-algorithms/hidden_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:58.5062093-08:00 | `nonabelian_convolution_complexity` | [Entropy and rare blocks in nonabelian convolution](complexity-theory/algebra-and-transforms/fourier-algorithms/nonabelian_convolution_complexity/README.md) |
| 2026-12-03 10:51:58.5635030-08:00 | `perfect_centerless_complexity_2026-12-02` | [Characteristic gaps in perfect centerless groups](complexity-theory/algebra-and-transforms/fourier-algorithms/perfect_centerless_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:58.6026530-08:00 | `subset_transform_complexity_2026-12-01` | [Subset convolution and component polynomials](complexity-theory/algebra-and-transforms/fourier-algorithms/subset_transform_complexity_2026-12-01/README.md) |
| 2026-12-03 10:51:58.9875048-08:00 | `binary_kernel_complexity` | [Binary tensor-product transforms](complexity-theory/algebra-and-transforms/fourier-algorithms/binary_kernel_complexity/README.md) |
| 2026-12-13 16:15:10.6392733-08:00 | `summary_complexity.zip` | [Precomputed summaries for grouped Fourier transforms](complexity-theory/algebra-and-transforms/fourier-algorithms/summary_complexity/README.md) |
| 2026-12-14 17:00:45.3462917-08:00 | `fourier_depth.zip` | [Logarithmic-depth Fourier circuits over arbitrary fields](complexity-theory/algebra-and-transforms/fourier-algorithms/fourier_depth/README.md) |
| 2026-12-14 20:51:03.6988243-08:00 | `complexity_results.zip` | [Group Fourier transforms and rectangular matrix batches](complexity-theory/algebra-and-transforms/fourier-algorithms/complexity_results/README.md) |
| 2026-12-15 10:35:23.0267892-08:00 | `nonabelian_harmonic_complexity.zip` | [Fourier transforms on nonabelian groups](complexity-theory/algebra-and-transforms/fourier-algorithms/nonabelian_harmonic_complexity/README.md) |
| 2026-12-15 11:28:46.5886799-08:00 | `fourier_extensions.zip` | [Bruhat FFTs and rank-one groups](complexity-theory/algebra-and-transforms/fourier-algorithms/fourier_extensions/README.md) |
| 2026-12-16 06:33:24.0646015-08:00 | `parabolic_lie_fft.zip` | [Parabolic transforms beyond rank one](complexity-theory/algebra-and-transforms/fourier-algorithms/parabolic_lie_fft/README.md) |

The parabolic transform paper (88) takes up the rank-two problem discussed in study 09. The perfect centerless construction strengthens the characteristic separation for convolution.

#### [Algebra multiplication and quivers](complexity-theory/algebra-and-transforms/algebra-multiplication/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:58.4312206-08:00 | `asymptotic_complexity_research_2026-12-02` | [Hard products with easy one-element calculus · Sparse two-local Hamiltonians without degree bounds · Arithmetic cost of one cubic coefficient](complexity-theory/algebra-and-transforms/algebra-multiplication/asymptotic_complexity_research_2026-12-02/README.md) |
| 2026-12-03 10:51:58.4451021-08:00 | `boolean_incidence_improvement` | [Adaptive Boolean incidence multiplication](complexity-theory/algebra-and-transforms/algebra-multiplication/boolean_incidence_improvement/README.md) |
| 2026-12-03 10:51:58.4935917-08:00 | `incidence_complexity` | [Incidence products on product posets](complexity-theory/algebra-and-transforms/algebra-multiplication/incidence_complexity/README.md) |
| 2026-12-03 10:51:58.5151919-08:00 | `path_algebra_complexity_2026-12-02` | [A longest-path law for acyclic quivers](complexity-theory/algebra-and-transforms/algebra-multiplication/path_algebra_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:58.5272371-08:00 | `path_algebra_instance_law` | [Reversing the path-algebra block decomposition](complexity-theory/algebra-and-transforms/algebra-multiplication/path_algebra_instance_law/README.md) |
| 2026-12-03 10:51:58.5498849-08:00 | `path_algebra_instance_law_2` | [Instance bounds from a path potential](complexity-theory/algebra-and-transforms/algebra-multiplication/path_algebra_instance_law_2/README.md) |
| 2026-12-03 10:51:58.5851152-08:00 | `proveit_complexity_results_2026-12-02` | [Multiplication beyond a semisimple quotient · Degree-constrained directed spanning forests](complexity-theory/algebra-and-transforms/algebra-multiplication/proveit_complexity_results_2026-12-02/README.md) |
| 2026-12-03 10:51:59.0346050-08:00 | `gorenstein_tensor_complexity_2026-12-02` | [Universal rank in local Gorenstein algebras](complexity-theory/algebra-and-transforms/algebra-multiplication/gorenstein_tensor_complexity_2026-12-02/README.md) |
| 2026-12-03 11:34:34.6512629-08:00 | `budgeted_tensor_sum_quiver_complexity_2026-12-03` | [Budgeted products and quiver layers](complexity-theory/algebra-and-transforms/algebra-multiplication/budgeted_tensor_sum_quiver_complexity_2026-12-03/README.md) |
| 2026-12-03 12:39:35.9600632-08:00 | `symmetric_operator_complexity_2026-12-03` | [Permutation-invariant operator multiplication](complexity-theory/algebra-and-transforms/algebra-multiplication/symmetric_operator_complexity_2026-12-03/README.md) |

For incidence products read the general poset paper before the Boolean improvement. For quivers, the longest-path law leads to two parallel instance analyses using masks and potentials. The budgeted paper uses both.

#### [Quantum simulation and observables](complexity-theory/algebra-and-transforms/quantum-computation/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:56.1287213-08:00 | `pauli_observable_complexity` | [Pauli observables and the commutation form](complexity-theory/algebra-and-transforms/quantum-computation/pauli_observable_complexity/README.md) |
| 2026-12-03 10:51:57.3937360-08:00 | `interaction_cycle_rank_simulation` | [Quantum simulation by interaction cycle rank](complexity-theory/algebra-and-transforms/quantum-computation/interaction_cycle_rank_simulation/README.md) |
| 2026-12-03 10:51:57.5293339-08:00 | `quantum_energy_density_2026-12-01` | [Quantum energy density from exact counting](complexity-theory/algebra-and-transforms/quantum-computation/quantum_energy_density_2026-12-01/README.md) |
| 2026-12-03 11:34:34.6187574-08:00 | `many_particle_complexity` | [Many-particle amplitudes in permutation symmetry sectors](complexity-theory/algebra-and-transforms/quantum-computation/many_particle_complexity/README.md) |

### [Matrix algorithms and functions](complexity-theory/matrices/README.md)

#### [Rectangular products and graph speedups](complexity-theory/matrices/matrix-algorithms/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:57.8570052-08:00 | `matrix_speedups_extended` | [Bottleneck paths, equality products and dynamic rank](complexity-theory/matrices/matrix-algorithms/matrix_speedups_extended/README.md) |
| 2026-12-03 10:51:57.9051284-08:00 | `online_matrix_latency_complexity` | [Latency limits for exact matrix queries](complexity-theory/matrices/matrix-algorithms/online_matrix_latency_complexity/README.md) |
| 2026-12-03 10:51:57.9963914-08:00 | `rectangular_mm_speedups` | [Rectangular products for shortest paths and witnesses](complexity-theory/matrices/matrix-algorithms/rectangular_mm_speedups/README.md) |
| 2026-12-03 10:51:58.0277726-08:00 | `sparse_dominance_lca_exponents_2026-12-02` | [Asymmetric sparse products, dominance and common ancestors](complexity-theory/matrices/matrix-algorithms/sparse_dominance_lca_exponents_2026-12-02/README.md) |
| 2026-12-03 10:51:58.0751838-08:00 | `weighted_threshold_research` | [Weighted threshold products and quantiles](complexity-theory/matrices/matrix-algorithms/weighted_threshold_research/README.md) |
| 2026-12-03 11:34:34.6292598-08:00 | `exact_rectangular_matrix_exponents` | [Closed-form bounds for dynamic inverse and paths](complexity-theory/matrices/matrix-algorithms/exact_rectangular_matrix_exponents/README.md) |

The papers on rectangular products give parallel applications, including different upper bounds for max-min products. Compare the output and preprocessing assumptions.

#### [Product correction, chains and powering](complexity-theory/matrices/matrix-products/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:57.7009516-08:00 | `displacement_rank_law` | [Correcting products with small displacement rank](complexity-theory/matrices/matrix-products/displacement_rank_law/README.md) |
| 2026-12-03 10:51:57.8076641-08:00 | `folded_rank_correction` | [Decoding folded syndromes for product correction](complexity-theory/matrices/matrix-products/folded_rank_correction/README.md) |
| 2026-12-03 10:51:57.8437759-08:00 | `low_rank_product_research` | [Rank-adaptive recovery of a matrix chain](complexity-theory/matrices/matrix-products/low_rank_product_research/README.md) |
| 2026-12-03 10:51:57.9163186-08:00 | `optimal_matrix_powering` | [Joint dimension and exponent costs for powering](complexity-theory/matrices/matrix-products/optimal_matrix_powering/README.md) |
| 2026-12-03 10:51:57.9779716-08:00 | `rank_error_verification` | [Verifying products with low-rank errors](complexity-theory/matrices/matrix-products/rank_error_verification/README.md) |
| 2026-12-03 10:51:57.9891493-08:00 | `rank_residual_research` | [Rank-sensitive correction with arbitrary cancellations](complexity-theory/matrices/matrix-products/rank_residual_research/README.md) |
| 2026-12-03 10:51:58.0073777-08:00 | `sharp_matrix_powering_laws` | [Powering low-rank perturbations of scalar matrices](complexity-theory/matrices/matrix-products/sharp_matrix_powering_laws/README.md) |
| 2026-12-03 10:51:58.0217694-08:00 | `sparse_chain_complexity` | [Output sparsity in products of dense chains](complexity-theory/matrices/matrix-products/sparse_chain_complexity/README.md) |
| 2026-12-03 11:34:34.6372633-08:00 | `matrix_sketch_rank_2026-12-03` | [Rigidity of optimal linear product sketches](complexity-theory/matrices/matrix-products/matrix_sketch_rank_2026-12-03/README.md) |

Read low-rank verification before folded correction and the rank-residual paper. The last gives sharper bounds for integer inputs with cancellation.

#### [Graph structure and matrix algorithms](complexity-theory/matrices/graph-matrices/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:55.7506613-08:00 | `deterministic_global_rigidity` | [Recognizing generic global rigidity](complexity-theory/matrices/graph-matrices/deterministic_global_rigidity/README.md) |
| 2026-12-03 10:51:57.6782474-08:00 | `clique_extension_research` | [Power laws for clique extension](complexity-theory/matrices/graph-matrices/clique_extension_research/README.md) |
| 2026-12-03 10:51:57.6902720-08:00 | `cycle_rank_path_statistics` | [Path matrix statistics beyond trees](complexity-theory/matrices/graph-matrices/cycle_rank_path_statistics/README.md) |
| 2026-12-03 10:51:57.8197937-08:00 | `four_cycle_research` | [Counting weighted four-cycles and edge sensitivity](complexity-theory/matrices/graph-matrices/four_cycle_research/README.md) |
| 2026-12-03 10:51:57.9328112-08:00 | `persistent_triangle_research` | [Cross-version sparse products and triangle traces](complexity-theory/matrices/graph-matrices/persistent_triangle_research/README.md) |
| 2026-12-03 10:51:58.0438342-08:00 | `tree_path_complexity` | [Batched path outer products on a tree](complexity-theory/matrices/graph-matrices/tree_path_complexity/README.md) |

The tree-path algorithm is the starting point for the cycle-rank extension. The versioned triangle paper studies graph histories. For generic rigidity, see the permanent-based hitting set in study 39.

#### [Spectral invariants and matrix functions](complexity-theory/matrices/matrix-functions/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:55.9587330-08:00 | `affine_defect_matrix_functions` | [Affine defect for few known eigenvalues](complexity-theory/matrices/matrix-functions/affine_defect_matrix_functions/README.md) |
| 2026-12-03 10:51:56.0462223-08:00 | `barrier_curvature_research` | [Computing log-determinant barrier curvature](complexity-theory/matrices/matrix-functions/barrier_curvature_research/README.md) |
| 2026-12-03 10:51:56.0647321-08:00 | `cyclic_spectral_complexity_2026-12-03` | [Hiding global spectral invariants in a block cycle](complexity-theory/matrices/matrix-functions/cyclic_spectral_complexity_2026-12-03/README.md) |
| 2026-12-03 10:51:56.0805928-08:00 | `determinant_coefficient_complexity` | [A single coefficient of a determinant series](complexity-theory/matrices/matrix-functions/determinant_coefficient_complexity/README.md) |
| 2026-12-03 10:51:56.1020500-08:00 | `determinant_complexity_2026-12-02` | [Matrix and Fourier costs in determinant coefficients](complexity-theory/matrices/matrix-functions/determinant_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:56.1896580-08:00 | `principal_angle_complexity` | [Principal angles from frames versus projectors](complexity-theory/matrices/matrix-functions/principal_angle_complexity/README.md) |
| 2026-12-03 10:51:56.2075088-08:00 | `principal_angle_complexity_2026-12-03` | [Principal-angle statistics with spare ambient dimension](complexity-theory/matrices/matrix-functions/principal_angle_complexity_2026-12-03/README.md) |
| 2026-12-03 10:51:56.2415186-08:00 | `proveit_asymptotic_complexity_2026-12-01_2` | [Low-rank Gaussian normalization versus full inversion · Reporting every witness of a thin product](complexity-theory/matrices/matrix-functions/proveit_asymptotic_complexity_2026-12-01_2/README.md) |
| 2026-12-03 10:51:56.4563379-08:00 | `remote_logdet_research` | [Remote coefficients of a log determinant](complexity-theory/matrices/matrix-functions/remote_logdet_research/README.md) |
| 2026-12-03 10:51:56.4890797-08:00 | `scalar_matrix_complexity_2026-12-01` | [Scalar statistics of banded matrices and Gram matrices](complexity-theory/matrices/matrix-functions/scalar_matrix_complexity_2026-12-01/README.md) |
| 2026-12-03 10:51:56.5642268-08:00 | `spectral_moment_hiding_2026-12-03` | [The first unknown spectral moment](complexity-theory/matrices/matrix-functions/spectral_moment_hiding_2026-12-03/README.md) |
| 2026-12-03 10:51:56.5818498-08:00 | `stationary_variance_complexity_2026-12-02` | [One variance under rank-one forcing](complexity-theory/matrices/matrix-functions/stationary_variance_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:56.5991689-08:00 | `trace_invariant_complexity` | [Classifying rational functions of matrix traces](complexity-theory/matrices/matrix-functions/trace_invariant_complexity/README.md) |
| 2026-12-03 10:51:58.9621911-08:00 | `asymptotic_complexity_research_2026-12-02_3` | [Drazin inverses after finite memory loss · Star tensors and polynomial comparison](complexity-theory/matrices/matrix-functions/asymptotic_complexity_research_2026-12-02_3/README.md) |
| 2026-12-03 11:34:34.6117548-08:00 | `affine_defect_arbitrary_spectra` | [Affine defect on arbitrary spectra](complexity-theory/matrices/matrix-functions/affine_defect_arbitrary_spectra/README.md) |
| 2026-12-03 11:34:34.6257580-08:00 | `sylvester_pole_rank` | [Pole rank and one Sylvester solution entry](complexity-theory/matrices/matrix-functions/sylvester_pole_rank/README.md) |

For affine defect, begin with the few-eigenvalue model, then read the extension to arbitrary spectra. For principal angles, compare frames and projectors before adding spare ambient dimension.

#### [Sparse and structured linear algebra](complexity-theory/matrices/sparse-matrix-functions/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:56.0079673-08:00 | `asymptotic_complexity_2026-12-02` | [Gaussian normalization on every bounded-degree expander · One attention loss with variable labels](complexity-theory/matrices/sparse-matrix-functions/asymptotic_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:56.1782232-08:00 | `planar_laplacian_complexity_2026-12-02` | [Shifted planar Laplacians and local covariance](complexity-theory/matrices/sparse-matrix-functions/planar_laplacian_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:56.5229553-08:00 | `sparse_gaussian_9_8` | [Gaussian determinants on degree-three graphs](complexity-theory/matrices/sparse-matrix-functions/sparse_gaussian_9_8/README.md) |
| 2026-12-03 10:51:56.5446640-08:00 | `spectral_complexity_2026-12-03` | [Thermal statistics on bounded-degree expanders](complexity-theory/matrices/sparse-matrix-functions/spectral_complexity_2026-12-03/README.md) |
| 2026-12-03 10:51:56.6253164-08:00 | `treewidth_inverse_research_2026-12-02` | [Full Laplacian inversion and all-pairs resistances](complexity-theory/matrices/sparse-matrix-functions/treewidth_inverse_research_2026-12-02/README.md) |
| 2026-12-03 10:51:56.6423939-08:00 | `treewidth_laplacian_research` | [Treewidth bounds for Laplacian statistics](complexity-theory/matrices/sparse-matrix-functions/treewidth_laplacian_research/README.md) |
| 2026-12-03 10:51:57.6547974-08:00 | `cauchy_displacement_research_2026-12-02` | [Scalar costs for Cauchy-like matrices](complexity-theory/matrices/sparse-matrix-functions/cauchy_displacement_research_2026-12-02/README.md) |
| 2026-12-03 10:51:57.6682482-08:00 | `cauchy_pseudoinverse_research_2026-12-03` | [Compressed Moore--Penrose inversion](complexity-theory/matrices/sparse-matrix-functions/cauchy_pseudoinverse_research_2026-12-03/README.md) |
| 2026-12-03 12:39:35.9359053-08:00 | `planar_spanning_tree_complexity` | [Weighted spanning trees through grid minors](complexity-theory/matrices/sparse-matrix-functions/planar_spanning_tree_complexity/README.md) |

For bounded treewidth, begin with the Laplacian results and then the general inverse problem. The expander and planar results impose different restrictions.

### [Tensor rank and conversion](complexity-theory/tensors/README.md)

#### [Tensors, matrices and data movement](complexity-theory/tensors/rank-and-data-movement/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:58.9767642-08:00 | `asymptotic_sum_formula` | [Asymptotic rank of matrix multiplication sums](complexity-theory/tensors/rank-and-data-movement/asymptotic_sum_formula/README.md) |
| 2026-12-03 10:51:58.9950147-08:00 | `circumradius_law_2026-12-02` | [Circumradius bounds for rectangular tensors](complexity-theory/tensors/rank-and-data-movement/circumradius_law_2026-12-02/README.md) |
| 2026-12-03 10:51:59.0560847-08:00 | `heterogeneous_matrix_batches` | [Logarithmic savings in heterogeneous batches](complexity-theory/tensors/rank-and-data-movement/heterogeneous_matrix_batches/README.md) |
| 2026-12-03 10:51:59.1439600-08:00 | `sharp_kronecker_rank_law` | [Rank savings in heterogeneous Kronecker products](complexity-theory/tensors/rank-and-data-movement/sharp_kronecker_rank_law/README.md) |
| 2026-12-03 10:51:59.2585445-08:00 | `tensor_three_cluster_research` | [Three clusters for planar spectral placements](complexity-theory/tensors/rank-and-data-movement/tensor_three_cluster_research/README.md) |
| 2026-12-03 11:59:22.4599676-08:00 | `matrix_multiplication_obstructions` | [Rectangular obstructions to the triple product property](complexity-theory/tensors/rank-and-data-movement/matrix_multiplication_obstructions/README.md) |
| 2026-12-13 16:15:48.5042124-08:00 | `local_bilinear.zip` | [Bilinear transforms with local constraints](complexity-theory/tensors/rank-and-data-movement/local_bilinear/README.md) |
| 2026-12-13 16:18:42.3601482-08:00 | `singular_tensor_transforms.zip` | [Circuit complexity of singular tensor transforms](complexity-theory/tensors/rank-and-data-movement/singular_tensor_transforms/README.md) |
| 2026-12-14 18:56:24.2385100-08:00 | `matrix_decompositions_pseudoinverse.zip` | [Matrix decompositions and the Moore–Penrose pseudoinverse](complexity-theory/tensors/rank-and-data-movement/matrix_decompositions_pseudoinverse/README.md) |
| 2026-12-14 20:23:40.5514442-08:00 | `euclidean_io_complexity.zip` | [Communication costs in memory hierarchies](complexity-theory/tensors/rank-and-data-movement/euclidean_io_complexity/README.md) |
| 2026-12-15 14:10:33.2287193-08:00 | `odd_tensor_rank.zip` | [Asymptotic rank of odd-order tensors](complexity-theory/tensors/rank-and-data-movement/odd_tensor_rank/README.md) |
| 2026-12-15 18:13:21.0821333-08:00 | `cuts_and_circuits.zip` | [Graph cuts and tensor contraction circuits](complexity-theory/tensors/rank-and-data-movement/cuts_and_circuits/README.md) |

The circumradius argument leads to the planar three-cluster study. The heterogeneous batch paper is followed by the sharper leading constant in the game and batching paper. The bounded-dimension classification is closely related to study 15.

#### [Tensor network contraction](complexity-theory/tensors/networks/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:57.0834666-08:00 | `anisotropic_theta_complexity` | [Variable bond dimensions on theta networks](complexity-theory/tensors/networks/anisotropic_theta_complexity/README.md) |
| 2026-12-03 10:51:57.4702076-08:00 | `proveit_complexity_dec02` | [Articulation laws for block tensor networks](complexity-theory/tensors/networks/proveit_complexity_dec02/README.md) |
| 2026-12-03 10:51:57.6065566-08:00 | `subcubic_tensor_complexity_2026-12-02` | [A minor threshold for tensor contraction](complexity-theory/tensors/networks/subcubic_tensor_complexity_2026-12-02/README.md) |

The minor threshold and parity law concern fixed graphs. For varying edge dimensions read the articulation results followed by the theta-network case.

#### [Graph tensors and shared resources](complexity-theory/tensors/graph-tensors/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:59.0440174-08:00 | `graph_tensor_rigidity` | [Rigidity of the odd-cycle packing bound](complexity-theory/tensors/graph-tensors/graph_tensor_rigidity/README.md) |
| 2026-12-03 10:51:59.0722080-08:00 | `multipartite_tensor_rank_research` | [Complete multipartite graph tensor ranks](complexity-theory/tensors/graph-tensors/multipartite_tensor_rank_research/README.md) |
| 2026-12-03 10:51:59.0867985-08:00 | `permuted_tensor_rank_research_2026-12-03` | [Rank loss under permuting tensor legs](complexity-theory/tensors/graph-tensors/permuted_tensor_rank_research_2026-12-03/README.md) |
| 2026-12-03 10:51:59.1083874-08:00 | `proveit_boundary_and_capacity_2026-12-01` | [Hypergraph shares and minimal spectral prices · Displacement of a spectral quantile transition](complexity-theory/tensors/graph-tensors/proveit_boundary_and_capacity_2026-12-01/README.md) |
| 2026-12-03 10:51:59.1373774-08:00 | `proveit_graph_tensor_rank_hardness` | [Coloring gaps and graph tensor rank](complexity-theory/tensors/graph-tensors/proveit_graph_tensor_rank_hardness/README.md) |
| 2026-12-03 10:51:59.2820677-08:00 | `tree_tensor_activation` | [Activation and subrank on a common tree](complexity-theory/tensors/graph-tensors/tree_tensor_activation/README.md) |
| 2026-12-03 12:39:35.9830610-08:00 | `graph_tensor_amortization_research` | [Amortization across graph tensor libraries](complexity-theory/tensors/graph-tensors/graph_tensor_amortization_research/README.md) |

Compare the graph coloring reduction with the subsequent result on permuting tensor legs. The hypergraph paper shares a package with the spectral-quantile study.

#### [Tensor conversion rates and decision problems](complexity-theory/tensors/conversion/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:59.0252070-08:00 | `cubical_tensor_conversion` | [Conversion rates on Boolean cubes](complexity-theory/tensors/conversion/cubical_tensor_conversion/README.md) |
| 2026-12-03 10:51:59.1668308-08:00 | `sharp_tensor_simulation_research` | [Optimal overhead for simulating tensors by graphs](complexity-theory/tensors/conversion/sharp_tensor_simulation_research/README.md) |
| 2026-12-03 10:51:59.2915823-08:00 | `tripartite_conversion` | [Conversion among tagged tripartite resources](complexity-theory/tensors/conversion/tripartite_conversion/README.md) |
| 2026-12-03 11:34:34.6572632-08:00 | `tensor_real_algebraic_completeness_2026-12-03` | [Real-algebraic completeness of star conversion](complexity-theory/tensors/conversion/tensor_real_algebraic_completeness_2026-12-03/README.md) |

The real-algebraic completeness paper answers the decision question in the star-tensor comparison paper. Compare planar conversion with the geometric rank bounds in the tensors topic.

#### [Coarsening and tensor spectra](complexity-theory/tensors/coarsening/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:59.0050255-08:00 | `coarsening_barrier` | [Transport bounds for switched matchings](complexity-theory/tensors/coarsening/coarsening_barrier/README.md) |
| 2026-12-03 10:51:59.0122145-08:00 | `coarsening_spectrum_research` | [Finite spectral tests and invisible antichains](complexity-theory/tensors/coarsening/coarsening_spectrum_research/README.md) |
| 2026-12-03 10:51:59.1750311-08:00 | `switched_wire_hierarchy` | [Exact levels of switched-wire coarsening](complexity-theory/tensors/coarsening/switched_wire_hierarchy/README.md) |
| 2026-12-03 10:51:59.1946179-08:00 | `tensor_coarsening_hierarchy_2026-12-01` | [Grouping tests with a growing number of parties](complexity-theory/tensors/coarsening/tensor_coarsening_hierarchy_2026-12-01/README.md) |
| 2026-12-03 10:51:59.2052207-08:00 | `tensor_dimension_hierarchies` | [Spectral dimension and grouping hierarchies](complexity-theory/tensors/coarsening/tensor_dimension_hierarchies/README.md) |
| 2026-12-03 10:51:59.2292957-08:00 | `tensor_geometry_results_2026-12-01` | [Growing coarsenings on a product grid · Planar optima for cyclic tensor conversion](complexity-theory/tensors/coarsening/tensor_geometry_results_2026-12-01/README.md) |
| 2026-12-03 10:51:59.2408095-08:00 | `tensor_order_universality` | [Boolean orders hidden by proper groupings](complexity-theory/tensors/coarsening/tensor_order_universality/README.md) |
| 2026-12-03 10:51:59.2497992-08:00 | `tensor_spectrum_conversion_gap` | [Noncrossing spectra and three-party groupings](complexity-theory/tensors/coarsening/tensor_spectrum_conversion_gap/README.md) |
| 2026-12-03 10:51:59.3062246-08:00 | `universal_tensor_sources` | [One source for every grouped perfect matching](complexity-theory/tensors/coarsening/universal_tensor_sources/README.md) |

Start with the spectral conversion gap for three groups. Two parallel hierarchy constructions then increase the number of retained groups. Universal sources and transport bounds address the limitations of these tests.

### [Exact and approximate counting](complexity-theory/counting/README.md)

#### [SAT, Max-SAT and circuit counting](complexity-theory/counting/sat/README.md)

Use biconnected incidence blocks for CNF. The finite-state compiler also accepts constraints specified by transition rules.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-13 14:55:23.2312176-08:00 | `sparse_outputs.zip` | [Hitting Set and sparse Max-SAT outputs](complexity-theory/counting/sat/sparse_outputs/README.md) |
| 2026-12-13 16:16:43.9196348-08:00 | `layer_count.zip` | [Counting solutions of shallow circuits](complexity-theory/counting/sat/layer_count/README.md) |
| 2026-12-14 16:55:55.0255377-08:00 | `sat_cyclic_core_2026-12-14.zip` | [SAT counting by cyclic core compression](complexity-theory/counting/sat/subexponential_sat/README.md) |
| 2026-12-14 16:56:46.2685601-08:00 | `subexponential_sat_progress.zip` | [Compilation of finite-state constraints](complexity-theory/counting/sat/subexponential_sat_progress/README.md) |
| 2026-12-14 16:57:28.1078735-08:00 | `subexponential_sat_cycles.zip` | [Cycle surplus and digit lifting in SAT](complexity-theory/counting/sat/subexponential_sat/README.md) |
| 2026-12-14 17:01:13.8066425-08:00 | `subexponential_sat.zip` | [Subexponential SAT with local parity tests](complexity-theory/counting/sat/subexponential_sat/README.md) |

#### [Projected counting and sampling](complexity-theory/counting/projected-counting/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:57.4421997-08:00 | `projected_constraint_counting` | [Prime-power projectors for local constraints](complexity-theory/counting/projected-counting/projected_constraint_counting/README.md) |
| 2026-12-12 17:58:47.0696725-08:00 | `perfect_projection.zip` | [Uniform sampling from projected solutions](complexity-theory/counting/projected-counting/perfect_projection/README.md) |
| 2026-12-13 16:18:04.4058932-08:00 | `fiber_spectra.zip` | [Projected counting through multiplicity spectra](complexity-theory/counting/projected-counting/fiber_spectra/README.md) |
| 2026-12-13 16:19:10.0544227-08:00 | `spectral_counting.zip` | [Counting circuit images and quantum supports](complexity-theory/counting/projected-counting/fiber_spectra/README.md) |

#### [Graph algorithms and exact counting](complexity-theory/counting/graph-algorithms/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:57.1488129-08:00 | `bounded_arboricity_complexity` | [Deletion to bounded arboricity](complexity-theory/counting/graph-algorithms/bounded_arboricity_complexity/README.md) |
| 2026-12-03 10:51:57.1793052-08:00 | `connected_counting_research` | [Relative counting of connected vertex sets](complexity-theory/counting/graph-algorithms/connected_counting_research/README.md) |
| 2026-12-03 10:51:57.2050411-08:00 | `connectivity_complexity_breakthrough` | [Approximation with connectivity gates](complexity-theory/counting/graph-algorithms/connectivity_complexity_breakthrough/README.md) |
| 2026-12-03 10:51:57.2363360-08:00 | `degree_constrained_forests` | [Degree-constrained spanning forests](complexity-theory/counting/graph-algorithms/degree_constrained_forests/README.md) |
| 2026-12-03 10:51:57.3168167-08:00 | `euler_tour_cycle_rank` | [Euler tours by cycle rank](complexity-theory/counting/graph-algorithms/euler_tour_cycle_rank/README.md) |
| 2026-12-03 10:51:57.5403355-08:00 | `quota_factor_research` | [Approximate counting with degree quotas](complexity-theory/counting/graph-algorithms/quota_factor_research/README.md) |
| 2026-12-03 10:51:57.5661634-08:00 | `signed_multicover_research` | [Minimal domination and minimal multicovers](complexity-theory/counting/graph-algorithms/signed_multicover_research/README.md) |
| 2026-12-03 10:51:58.6726184-08:00 | `exact_connectivity_and_hidden_state_reconstruction_2026-12-02` | [Exact connectivity profiles by independence number · Hidden linear systems at the optimal query horizon](complexity-theory/counting/graph-algorithms/exact_connectivity_and_hidden_state_reconstruction_2026-12-02/README.md) |
| 2026-12-03 10:51:58.8862963-08:00 | `reliability_research` | [Reliability of cubic bipartite networks](complexity-theory/counting/graph-algorithms/reliability_research/README.md) |
| 2026-12-12 17:34:39.1075863-08:00 | `tour_spectra.zip` | [Distinct costs of Hamiltonian tours](complexity-theory/counting/graph-algorithms/tour_spectra/README.md) |
| 2026-12-12 17:59:47.3047676-08:00 | `long_paths.zip` | [Long paths, cycles and detours](complexity-theory/counting/graph-algorithms/long_paths/README.md) |
| 2026-12-12 18:37:39.6612390-08:00 | `feedback_sets.zip` | [Counting feedback vertex sets](complexity-theory/counting/graph-algorithms/feedback_sets/README.md) |
| 2026-12-13 15:31:42.8428301-08:00 | `dense_counts.zip` | [Exact counting for dense structured matrices](complexity-theory/counting/graph-algorithms/dense_counts/README.md) |
| 2026-12-13 16:56:31.2388641-08:00 | `pseudoforests.zip` | [Counting pseudoforests without multiplicity](complexity-theory/counting/graph-algorithms/pseudoforests/README.md) |
| 2026-12-14 11:38:15.0862003-08:00 | `bounded_degree_counts.zip` | [Counting vertex covers and bounded-degree deletions](complexity-theory/counting/graph-algorithms/bounded_degree_counts/README.md) |
| 2026-12-14 13:00:22.9612237-08:00 | `split_polar_counts.zip` | [Counting split graph deletions and colorings](complexity-theory/counting/graph-algorithms/split_polar_counts/README.md) |

The connected-subset counter leads to the connectivity-gate and linear-hashing papers. For degree constraints compare forest counts with the Euler-tour reduction. Path matrices have a separate topic.

#### [Permanents and Hamiltonian sums](complexity-theory/counting/permanents/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:57.0210513-08:00 | `ProveIt_Asymptotic_Complexity_2026-12-01` | [Length distributions for sparse-plus-low-rank paths · Bounded-dimension tensor transforms](complexity-theory/counting/permanents/ProveIt_Asymptotic_Complexity_2026-12-01/README.md) |
| 2026-12-03 10:51:57.1207517-08:00 | `block_local_hamiltonian_2026-12-02` | [Hamiltonian sums with block-local sparse corrections](complexity-theory/counting/permanents/block_local_hamiltonian_2026-12-02/README.md) |
| 2026-12-03 10:51:57.2230255-08:00 | `cycle_profile_research` | [Cycle profiles of sparse-plus-low-rank matrices](complexity-theory/counting/permanents/cycle_profile_research/README.md) |
| 2026-12-03 10:51:57.3614240-08:00 | `hamiltonian_feedback_rank_2026-12-01` | [Hamiltonian sums by feedback edges](complexity-theory/counting/permanents/hamiltonian_feedback_rank_2026-12-01/README.md) |
| 2026-12-03 10:51:57.5761673-08:00 | `sparse_lowrank_exact_research` | [Sparse-plus-low-rank permanents and hafnians](complexity-theory/counting/permanents/sparse_lowrank_exact_research/README.md) |
| 2026-12-03 10:51:57.5889159-08:00 | `sparse_lowrank_hamiltonian` | [Hamiltonian sums by sparse entry count](complexity-theory/counting/permanents/sparse_lowrank_hamiltonian/README.md) |
| 2026-12-03 10:51:58.8224310-08:00 | `near_identity_permanent` | [Permanent hardness close to identity](complexity-theory/counting/permanents/near_identity_permanent/README.md) |
| 2026-12-03 10:51:58.9159741-08:00 | `spectral_permanent_no_exceptions_2026-12-01` | [Every balanced two-point spectrum](complexity-theory/counting/permanents/spectral_permanent_no_exceptions_2026-12-01/README.md) |
| 2026-12-03 10:51:58.9239708-08:00 | `spectral_permanent_research` | [Local hardness on fixed spectral orbits](complexity-theory/counting/permanents/spectral_permanent_research/README.md) |
| 2026-12-03 13:34:09.8449531-08:00 | `balanced_hamiltonian_permanents` | [Hamiltonian cycles in balanced positive matrices](complexity-theory/counting/permanents/balanced_hamiltonian_permanents/README.md) |

Begin with sparse-plus-low-rank permanents, then Hamiltonian sums by sparse entries, feedback edges and individual blocks. Cycle profiles and path distributions give other outputs. For spectral estimates read the initial paper before the no-exceptions version.

#### [Integer constraints, flows and matroids](complexity-theory/counting/integer-counting/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:57.2682145-08:00 | `dense_global_capacity` | [Dense constraints at sparse capacity cost](complexity-theory/counting/integer-counting/dense_global_capacity/README.md) |
| 2026-12-03 10:51:57.3015961-08:00 | `determinant_partition_research` | [Common bases and determinant partition sums](complexity-theory/counting/integer-counting/determinant_partition_research/README.md) |
| 2026-12-03 10:51:57.3337891-08:00 | `exact_delta_network` | [Exact budgets in projected delta-matroid networks](complexity-theory/counting/integer-counting/exact_delta_network/README.md) |
| 2026-12-03 10:51:57.4091236-08:00 | `mass_budget_counting` | [Counting by total row capacity](complexity-theory/counting/integer-counting/mass_budget_counting/README.md) |
| 2026-12-03 10:51:57.4252001-08:00 | `pfaffian_monoid_complexity` | [Global monoid constraints on Pfaffian networks](complexity-theory/counting/integer-counting/pfaffian_monoid_complexity/README.md) |
| 2026-12-03 10:51:57.4542000-08:00 | `projected_flow_complexity` | [Distinct visible restrictions of optimal flows](complexity-theory/counting/integer-counting/projected_flow_complexity/README.md) |
| 2026-12-03 10:51:57.6274268-08:00 | `submodular_flow_research` | [Approximate counting of optimal submodular flows](complexity-theory/counting/integer-counting/submodular_flow_research/README.md) |
| 2026-12-03 12:50:20.2968096-08:00 | `gibbs_flow_research` | [Gibbs weights on bounded integral flows](complexity-theory/counting/integer-counting/gibbs_flow_research/README.md) |

Total-capacity counting is extended by the dense global constraints paper. For optimal submodular flows, read the full counter before the projection onto visible coordinates.

#### [Partition functions and interaction rank](complexity-theory/counting/partition-functions/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:57.0674091-08:00 | `adaptive_rank_research` | [Adaptive contraction by interaction rank](complexity-theory/counting/partition-functions/adaptive_rank_research/README.md) |
| 2026-12-03 10:51:57.1036786-08:00 | `block_holant_research` | [Histogram constraints and block cycle rank](complexity-theory/counting/partition-functions/block_holant_research/README.md) |
| 2026-12-03 10:51:57.4832011-08:00 | `quadratic_sparsification_research` | [Certified histograms for quadratic energies](complexity-theory/counting/partition-functions/quadratic_sparsification_research/README.md) |
| 2026-12-03 10:51:57.5516278-08:00 | `rank_interaction_counting` | [Low-rank pair interactions on large domains](complexity-theory/counting/partition-functions/rank_interaction_counting/README.md) |
| 2026-12-03 10:51:57.6168517-08:00 | `subexponential_exact_counting` | [Potts polynomials and spin-glass energy counts](complexity-theory/counting/partition-functions/subexponential_exact_counting/README.md) |

The adaptive-rank algorithm develops the low-rank pair-interaction method by choosing the contraction basis locally.

### [Hardness and exact inference](complexity-theory/hardness-and-inference/README.md)

#### [Matching and spanning tree hardness](complexity-theory/hardness-and-inference/matching-hardness/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:58.6324735-08:00 | `checkerboard-permanent` | [The permanent on one checkerboard color](complexity-theory/hardness-and-inference/matching-hardness/checkerboard-permanent/README.md) |
| 2026-12-03 10:51:58.6594051-08:00 | `cubic_matching_research` | [Perfect matchings in cubic graphs of large girth](complexity-theory/hardness-and-inference/matching-hardness/cubic_matching_research/README.md) |
| 2026-12-03 10:51:58.9394738-08:00 | `stochastic_matching_research` | [Rare deficiencies in dense stochastic matching](complexity-theory/hardness-and-inference/matching-hardness/stochastic_matching_research/README.md) |
| 2026-12-03 10:51:58.9477312-08:00 | `stochastic_matching_research_2` | [Stochastic matching on nearly acyclic hosts](complexity-theory/hardness-and-inference/matching-hardness/stochastic_matching_research_2/README.md) |
| 2026-12-03 12:50:20.4324291-08:00 | `spanning_tree_overlap_research_2026-12-03` | [Overlap of two random spanning trees](complexity-theory/hardness-and-inference/matching-hardness/spanning_tree_overlap_research_2026-12-03/README.md) |

The two stochastic matching papers treat dense and sparse hosts in parallel. The download suffix gives no scientific ordering.

#### [Expected determinants and independence](complexity-theory/hardness-and-inference/expected-determinants/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:58.6162199-08:00 | `annealed_determinant_precision_2026-12-02` | [A precision hierarchy for weak random determinants](complexity-theory/hardness-and-inference/expected-determinants/annealed_determinant_precision_2026-12-02/README.md) |
| 2026-12-03 10:51:58.6252238-08:00 | `annealed_determinant_spectral_law` | [Weak noncommuting determinant updates](complexity-theory/hardness-and-inference/expected-determinants/annealed_determinant_spectral_law/README.md) |
| 2026-12-03 10:51:58.6929884-08:00 | `fixed_coupling_determinants_2026-12-02` | [Fixed-coupling hardness through long paths](complexity-theory/hardness-and-inference/expected-determinants/fixed_coupling_determinants_2026-12-02/README.md) |
| 2026-12-03 10:51:58.7457116-08:00 | `limited_independence_determinants` | [Limited independence and rank-one updates](complexity-theory/hardness-and-inference/expected-determinants/limited_independence_determinants/README.md) |
| 2026-12-03 10:51:58.8129868-08:00 | `maximal_independence_determinant_2026-12-02` | [Maximal incomplete independence for determinants](complexity-theory/hardness-and-inference/expected-determinants/maximal_independence_determinant_2026-12-02/README.md) |
| 2026-12-03 10:51:58.8758784-08:00 | `rank_two_annealed_determinant` | [A rank-two threshold for expected determinants](complexity-theory/hardness-and-inference/expected-determinants/rank_two_annealed_determinant/README.md) |

Start with rank-two updates. Coupling and precision give different hardness regimes. For correlated variables, compare the limited-independence construction with the maximal-independence threshold.

#### [Gaussian, optical and local inference](complexity-theory/hardness-and-inference/inference-hardness/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:58.6453441-08:00 | `complexity_transfers_2026-12-02` | [Inverse assignment inference near uniformity · Linear hashing for connected subsets](complexity-theory/hardness-and-inference/inference-hardness/complexity_transfers_2026-12-02/README.md) |
| 2026-12-03 10:51:58.7005612-08:00 | `gaussian_inference_research` | [Exact inference near a Gaussian density](complexity-theory/hardness-and-inference/inference-hardness/gaussian_inference_research/README.md) |
| 2026-12-03 10:51:58.7094989-08:00 | `gaussian_orthant_complexity` | [A single Gaussian orthant](complexity-theory/hardness-and-inference/inference-hardness/gaussian_orthant_complexity/README.md) |
| 2026-12-03 10:51:58.7234999-08:00 | `gaussian_random_observations_complexity` | [Gaussian leaf variance after random observations](complexity-theory/hardness-and-inference/inference-hardness/gaussian_random_observations_complexity/README.md) |
| 2026-12-03 10:51:58.7557912-08:00 | `local_inference_hardness_2026-11-30` | [One assignment marginal near uniformity](complexity-theory/hardness-and-inference/inference-hardness/local_inference_hardness_2026-11-30/README.md) |
| 2026-12-03 10:51:58.7757846-08:00 | `local_probabilities_and_rational_rank` | [Local optical transition probabilities · Rational orthogonal dimension with local realizations](complexity-theory/hardness-and-inference/inference-hardness/local_probabilities_and_rational_rank/README.md) |
| 2026-12-03 10:51:58.8480468-08:00 | `proveit_three_player_games_and_gaussian_moments_2026-12-01` | [Gaussian moment matching with hard normalization · Rational symmetric equilibria with three players](complexity-theory/hardness-and-inference/inference-hardness/proveit_three_player_games_and_gaussian_moments_2026-12-01/README.md) |

#### [Spin systems and local observables](complexity-theory/hardness-and-inference/spin-models/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:58.7365719-08:00 | `grid_spin_complexity` | [Weakly coupled square lattices](complexity-theory/hardness-and-inference/spin-models/grid_spin_complexity/README.md) |
| 2026-12-03 10:51:58.7955188-08:00 | `logarithmic_girth_hardcore_circuits` | [Hard-core polynomials on high-girth cubic graphs](complexity-theory/hardness-and-inference/spin-models/logarithmic_girth_hardcore_circuits/README.md) |
| 2026-12-03 10:51:58.8338348-08:00 | `planar_boundary_complexity` | [Boundary variables in planar hard-core models](complexity-theory/hardness-and-inference/spin-models/planar_boundary_complexity/README.md) |
| 2026-12-03 10:51:58.9314750-08:00 | `spin_hierarchy_research_2026-12-02` | [One spin interaction across the arithmetic hierarchy](complexity-theory/hardness-and-inference/spin-models/spin_hierarchy_research_2026-12-02/README.md) |
| 2026-12-03 12:39:35.9660697-08:00 | `homogeneous_parity_research_2026-12-03` | [Global parity under exact local independence](complexity-theory/hardness-and-inference/spin-models/homogeneous_parity_research_2026-12-03/README.md) |
| 2026-12-03 12:39:35.9750647-08:00 | `spin_threshold_research` | [A one-bit marginal decision at high temperature](complexity-theory/hardness-and-inference/spin-models/spin_threshold_research/README.md) |
| 2026-12-03 12:50:20.3618870-08:00 | `ising_screened_correlation_research` | [One screened Ising correlation](complexity-theory/hardness-and-inference/spin-models/ising_screened_correlation_research/README.md) |
| 2026-12-03 12:50:20.3896018-08:00 | `shared_interaction_hardness` | [One shared stochastic interaction](complexity-theory/hardness-and-inference/spin-models/shared_interaction_hardness/README.md) |

### [Games and optimization](complexity-theory/games-and-optimization/README.md)

#### [Equilibria and stochastic games](complexity-theory/games-and-optimization/games/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:58.1680365-08:00 | `asymptotic_complexity_2026-12-02_2` | [Mean-payoff games and sharp batch amortization](complexity-theory/games-and-optimization/games/asymptotic_complexity_2026-12-02_2/README.md) |
| 2026-12-03 10:51:58.2538832-08:00 | `exact_parametric_stochastic_games` | [Polynomial delay for parametric stochastic games](complexity-theory/games-and-optimization/games/exact_parametric_stochastic_games/README.md) |
| 2026-12-03 10:51:58.3124028-08:00 | `rational_optimal_policy_threshold` | [Rational optimal policies at short horizons](complexity-theory/games-and-optimization/games/rational_optimal_policy_threshold/README.md) |
| 2026-12-03 10:51:58.3294554-08:00 | `rational_team_games` | [Rational symmetric equilibrium in four-player teams](complexity-theory/games-and-optimization/games/rational_team_games/README.md) |
| 2026-12-03 10:51:58.3727080-08:00 | `three_player_equilibrium` | [Three-player equilibrium via paired multipliers](complexity-theory/games-and-optimization/games/three_player_equilibrium/README.md) |
| 2026-12-03 10:51:58.3867087-08:00 | `three_player_team_games` | [Three-player equilibrium via an elliptic curve](complexity-theory/games-and-optimization/games/three_player_team_games/README.md) |
| 2026-12-03 10:51:58.4020808-08:00 | `welfare_optimization_threshold` | [Rational welfare optimization in team games](complexity-theory/games-and-optimization/games/welfare_optimization_threshold/README.md) |

Read the four-player rational team construction first. The paired-multiplier and elliptic-curve arguments give distinct three-player proofs. The welfare threshold uses both. A companion to the Gaussian moment paper treats symmetric equilibria.

#### [Integer, convex and semidefinite optimization](complexity-theory/games-and-optimization/optimization/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-12-03 10:51:58.0993199-08:00 | `ai_math_research` | [Graver norms and normalized determinants · List recovery of integral lattice isometries](complexity-theory/games-and-optimization/optimization/ai_math_research/README.md) |
| 2026-12-03 10:51:58.2114743-08:00 | `asymptotic_complexity_barriers_2026-12-02` | [Convex mixing in local face search · Counting hardness of group-algebra rank](complexity-theory/games-and-optimization/optimization/asymptotic_complexity_barriers_2026-12-02/README.md) |
| 2026-12-03 10:51:58.2416527-08:00 | `elliptope_rank_gap_2026-12-02` | [Rational correlation matrices of rank two or three](complexity-theory/games-and-optimization/optimization/elliptope_rank_gap_2026-12-02/README.md) |
| 2026-12-03 10:51:58.2658899-08:00 | `geometric_sdp_lower_bounds` | [Common semidefinite relaxations for matching and tours](complexity-theory/games-and-optimization/optimization/geometric_sdp_lower_bounds/README.md) |
| 2026-12-03 10:51:58.3390440-08:00 | `regular_graph_sdp_threshold` | [Cut-parity thresholds for regular graphs](complexity-theory/games-and-optimization/optimization/regular_graph_sdp_threshold/README.md) |
| 2026-12-03 10:51:58.3631877-08:00 | `subquadratic_determinant_ilp_2026-12-01` | [Min-plus convolution for integer programs](complexity-theory/games-and-optimization/optimization/subquadratic_determinant_ilp_2026-12-01/README.md) |

The local search and semidefinite papers address different models. For matrix games and stochastic policies use the games guide.

## [Persistent sequences](persistent-sequences/README.md)

TideSeq describes itself as a follow-up to SliceJoin and includes its code for comparison. RankSort studies sorting a slice.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-12 17:31:56.8728601-08:00 | `ranksort.zip` | [Persistent sorting and range statistics](persistent-sequences/ranksort/README.md) |
| 2026-12-12 18:05:17.4127487-08:00 | `slicejoin.zip` | [SliceJoin and constant-time sequence cuts](persistent-sequences/slicejoin/README.md) |
| 2026-12-12 18:36:41.8680249-08:00 | `tideseq.zip` | [TideSeq and persistent sequence updates](persistent-sequences/tideseq/README.md) |

## [Unknot recognition](unknot-recognition/README.md)

The open-resolution paper cites the December 2 diagram compiler. The short-products paper then cites the open-resolution paper. The balanced-block paper develops a separate argument from ProveIt Report 39.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-02 09:49:06.1961201-08:00 | `unknot_balanced_blocks.zip` | [Balanced underpass blocks for unknot recognition](unknot-recognition/unknot_balanced_blocks/README.md) |
| 2026-12-02 09:50:15.9157024-08:00 | `unknot_detection_2026-12-02.zip` | [Compiling knot diagrams into real equations](unknot-recognition/unknot_detection/README.md) |
| 2026-12-12 17:37:52.0643987-08:00 | `unknot_trees.zip` | [Unknot recognition by counting open resolutions](unknot-recognition/unknot_trees/README.md) |
| 2026-12-12 18:18:14.2177294-08:00 | `unknot_width.zip` | [Short products and unknot recognition](unknot-recognition/unknot_width/README.md) |

## [Number theory](number-theory/README.md)

### [Digits of π and Diophantine approximation](number-theory/pi-digits/README.md)

Start with digit changes. Five parallel studies develop local blocks, hierarchical digits, sparse complexity, sparse blocks and repeated factors. Weighted blocks and common denominators complete the eight source packages used by several later studies. The algebraic-bases paper surveys later results on partial quotients and edits.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-12 18:26:08.1450921-08:00 | `pi_digit_changes.zip` | [Digit changes and prediction in π](number-theory/pi-digits/pi_digit_changes/README.md) |
| 2026-12-13 17:22:31.2988827-08:00 | `pi_local_blocks.zip` | [Local block complexity and multiples of π](number-theory/pi-digits/pi_local_blocks/README.md) |
| 2026-12-13 17:22:54.7982311-08:00 | `pi_hierarchical_digits.zip` | [Digits of π versus binary substitutions](number-theory/pi-digits/pi_hierarchical_digits/README.md) |
| 2026-12-13 17:23:37.1056316-08:00 | `pi_sparse_complexity.zip` | [Sparse complexity and digit series of π](number-theory/pi-digits/pi_sparse_complexity/README.md) |
| 2026-12-13 17:24:06.8920697-08:00 | `pi_sparse_blocks.zip` | [Sparse multipliers and joint blocks of π](number-theory/pi-digits/pi_sparse_blocks/README.md) |
| 2026-12-13 17:24:23.8074871-08:00 | `pi_block_complexity.zip` | [Repeated factors in the digits of π](number-theory/pi-digits/pi_block_complexity/README.md) |
| 2026-12-13 17:47:44.6901181-08:00 | `pi_weighted_blocks.zip` | [Weighted separation of digit blocks in π](number-theory/pi-digits/pi_weighted_blocks/README.md) |
| 2026-12-13 18:00:46.7131669-08:00 | `pi_common_denominators.zip` | [Common denominators for blocks of π](number-theory/pi-digits/pi_common_denominators/README.md) |
| 2026-12-13 18:23:19.4369147-08:00 | `pi_edit_distance.zip` | [Edit distance and mixed-base separation for π](number-theory/pi-digits/pi_edit_distance/README.md) |
| 2026-12-13 18:23:55.1455034-08:00 | `pi_smooth_digit_structure.zip` | [Additive structure and Gaussian fluctuations in π](number-theory/pi-digits/pi_smooth_digit_structure/README.md) |
| 2026-12-13 18:24:21.2420437-08:00 | `pi_smooth_radices.zip` | [Overlapping blocks and varying radices in π](number-theory/pi-digits/pi_smooth_radices/README.md) |
| 2026-12-13 18:31:56.3698290-08:00 | `pi_robust_digits.zip` | [Robust digit complexity and rational transforms of π](number-theory/pi-digits/pi_robust_digits/README.md) |
| 2026-12-13 18:40:59.4443406-08:00 | `pi_partial_quotients_and_bases.zip` | [Partial quotients and limits of normality arguments](number-theory/pi-digits/pi_partial_quotients_and_bases/README.md) |
| 2026-12-14 11:03:04.6792027-08:00 | `pi_algebraic_bases_palindromes_bbp.zip` | [Algebraic bases, palindromes and BBP constants](number-theory/pi-digits/pi_algebraic_bases_palindromes_bbp/README.md) |

### [Periods, transcendence and zeta values](number-theory/periods/README.md)

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-12 10:25:35.2799738-08:00 | `zeta_relations.zip` | [Algebraic relations among Dedekind zeta values](number-theory/periods/zeta_relations/README.md) |
| 2026-12-12 14:44:34.2443070-08:00 | `period_ring.zip` | [The reciprocal of π and ordinary periods](number-theory/periods/period_ring/README.md) |
| 2026-12-12 15:36:09.1927890-08:00 | `period_exponentials.zip` | [Exponentials over the field of periods](number-theory/periods/period_exponentials/README.md) |
| 2026-12-12 15:59:05.2412981-08:00 | `closed_periods.zip` | [Closed periods, weights and modular forms](number-theory/periods/closed_periods/README.md) |
| 2026-12-12 16:20:08.3531664-08:00 | `cm_gamma.zip` | [CM periods and rational gamma values](number-theory/periods/cm_gamma/README.md) |
| 2026-12-12 16:59:30.5866660-08:00 | `period_heights.zip` | [Periods and the rank of Faltings heights](number-theory/periods/period_heights/README.md) |
| 2026-12-12 17:40:17.9068464-08:00 | `implicit_periods.zip` | [Exponential algebraicity of periods](number-theory/periods/implicit_periods/README.md) |

### [The Riemann hypothesis in PRA and iPRA](number-theory/riemann-hypothesis/README.md)

The two source reviews form a sequence. The December 14 review revisits nine tasks from December 13. The December 10 documents study three separate components in pairs, covering the twist, determinant and Landau continuation.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-10 16:14:04.3968234-08:00 | `effective_twist_ipra.zip` | [Uniform margins for auxiliary twists](number-theory/riemann-hypothesis/effective_twist_ipra/README.md) |
| 2026-12-10 16:14:24.9346398-08:00 | `ipra_determinant_audit.zip` | [The selected-cutoff determinant inequality in iPRA](number-theory/riemann-hypothesis/ipra_determinant_audit/README.md) |
| 2026-12-10 16:14:35.5367450-08:00 | `finite_landau_ipra_research.zip` | [Landau continuation on a finite strip grid](number-theory/riemann-hypothesis/finite_landau_ipra_research/README.md) |
| 2026-12-10 16:22:09.3242090-08:00 | `effective_twist_choice.zip` | [Choosing an auxiliary quadratic twist](number-theory/riemann-hypothesis/effective_twist_choice/README.md) |
| 2026-12-10 16:29:06.1273966-08:00 | `determinant_pra_audit.zip` | [Auditing the determinant branch in PRA](number-theory/riemann-hypothesis/determinant_pra/README.md) |
| 2026-12-10 16:40:35.5742275-08:00 | `finite_landau_ipra.zip` | [Landau continuation and parameter dependencies](number-theory/riemann-hypothesis/finite_landau_ipra/README.md) |
| 2026-12-13 20:41:34.1901537-08:00 | `rh_ipra_last_mile.zip` | [A proposed iPRA derivation of ordinary RH](number-theory/riemann-hypothesis/rh_ipra_last_mile/README.md) |
| 2026-12-14 07:36:06.5246861-08:00 | `rh_ipra_frontier.zip` | [Local rank obstructions in the RH proof plan](number-theory/riemann-hypothesis/rh_ipra_frontier/README.md) |

## [Analysis and special functions](analysis/README.md)

### [Fabius and Rvachev functions](analysis/fabius-rvachev/README.md)

The inversion paper uses the asymptotic expansion at zero. For the Fourier work, the lobe paper builds on the peaks paper and both studies of valleys.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-13 19:07:56.8858442-08:00 | `fabius_asymptotics.zip` | [Fabius asymptotics at zero](analysis/fabius-rvachev/fabius_asymptotics/README.md) |
| 2026-12-13 20:33:42.5738705-08:00 | `fabius_exact.zip` | [Exact Fabius values and q-analogs](analysis/fabius-rvachev/fabius_exact/README.md) |
| 2026-12-14 08:35:14.9843378-08:00 | `fabius_inverse.zip` | [Inverting the Fabius function near zero](analysis/fabius-rvachev/fabius_inverse/README.md) |
| 2026-12-14 09:43:51.7209244-08:00 | `up_fourier_frontiers.zip` | [Rare Fourier valleys of Rvachev functions](analysis/fabius-rvachev/up_fourier_frontiers/README.md) |
| 2026-12-14 09:50:20.5151323-08:00 | `rvachev_peaks.zip` | [Fourier peaks on dyadic annuli](analysis/fabius-rvachev/rvachev_peaks/README.md) |
| 2026-12-14 10:03:49.6836301-08:00 | `fabius_fourier_frontiers.zip` | [Fourier valleys of the Fabius–Rvachev function](analysis/fabius-rvachev/fabius_fourier_frontiers/README.md) |
| 2026-12-14 11:31:33.5019559-08:00 | `rvachev_lobes.zip` | [Fourier lobes of the Rvachev up-function](analysis/fabius-rvachev/rvachev_lobes/README.md) |

### [q-series, q-products and partitions](analysis/q-series/README.md)

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-14 10:27:09.1952130-08:00 | `Gaussian_Coefficient_Calculus_II.zip` | [Gaussian coefficient calculus, volume II](analysis/q-series/Gaussian_Coefficient_Calculus_II/README.md) |
| 2026-12-14 11:33:34.9408726-08:00 | `inverse_q_products.zip` | [Inverse branches of q-products](analysis/q-series/inverse_q_products/README.md) |
| 2026-12-14 12:24:08.5563618-08:00 | `theta_minors.zip` | [Minors of the Andrews–Gordon products](analysis/q-series/theta_minors/README.md) |
| 2026-12-14 12:51:57.3474834-08:00 | `inverse_q_analogs_frontiers.zip` | [Inverting q-products and Gaussian coefficients](analysis/q-series/inverse_q_analogs_frontiers/README.md) |
| 2026-12-14 12:54:12.9497855-08:00 | `boundary_limits.zip` | [Boundary limits of basic hypergeometric series](analysis/q-series/boundary_limits/README.md) |
| 2026-12-14 13:43:49.0012847-08:00 | `theta_bailey_partition_frontiers.zip` | [Theta products, Bailey kernels, and partition identities](analysis/q-series/theta_bailey_partition_frontiers/README.md) |
| 2026-12-14 14:01:44.0650583-08:00 | `basic_hypergeometric_qgamma_frontiers.zip` | [The q-gamma minimum and hypergeometric summation](analysis/q-series/basic_hypergeometric_qgamma_frontiers/README.md) |

### [Lerch zeros and polylogarithms](analysis/lerch-polylogarithms/README.md)

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-14 15:07:23.4105120-08:00 | `lerch_zeros.zip` | [Exceptional zeros of the Lerch transcendent](analysis/lerch-polylogarithms/lerch_zeros/README.md) |
| 2026-12-14 18:11:10.8828877-08:00 | `polylogarithm_identities.zip` | [Gaussian harmonic sums and polylogarithm identities](analysis/lerch-polylogarithms/polylogarithm_identities/README.md) |
| 2026-12-14 20:03:56.9666905-08:00 | `lerch_spectrum.zip` | [Asymptotics of Lerch zero collisions](analysis/lerch-polylogarithms/lerch_spectrum/README.md) |

### [Infinite series and universal sampling](analysis/series-and-sampling/README.md)

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-11-24 17:32:12.8873565-08:00 | `Novel theorem request.pdf` | [The programmable shuffle theorem](analysis/series-and-sampling/programmable_shuffle/README.md) |
| 2026-11-24 17:53:28.4555393-08:00 | `Novel counterintuitive theorem - Claude.pdf` | [A signal that every sampling rate can read as anything](analysis/series-and-sampling/universal_sampling/README.md) |
| 2026-11-24 18:20:06.2676088-08:00 | `Algorithm Proof Harmonic Series Theorem.pdf` | [The Algorithm-Proof Harmonic Series Theorem](analysis/series-and-sampling/algorithm_proof_harmonic_series/README.md) |
| 2026-11-24 18:21:24.3116983-08:00 | `Infinite Spreadsheet Theorem.pdf` | [The infinite spreadsheet paradox](analysis/series-and-sampling/infinite_spreadsheet/README.md) |

### [Gamma asymptotics and sinc integrals](analysis/special-function-identities/README.md)

The two Stirling reports answer the same coefficient question. The longer treatment compares several representations. The shorter one focuses on Taylor coefficients and Lagrange inversion.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-11-25 15:15:04.6089510-08:00 | `Verify Integral Identities.pdf` | [Absolute integrals of products of sinc functions](analysis/special-function-identities/sinc_integrals/README.md) |
| 2026-11-25 15:27:33.3607783-08:00 | `Alternative Stirling Coefficients.pdf` | [Alternative expressions for the Stirling coefficients](analysis/special-function-identities/stirling_coefficient_formulas/README.md) |
| 2026-11-25 15:29:22.4396492-08:00 | `Alternative Stirling Coefficients (2).pdf` | [Alternative Stirling coefficients by coefficient extraction](analysis/special-function-identities/stirling_taylor_coefficients/README.md) |

## [Geometry and topology](geometry/README.md)

### [Minimum-volume enclosing tetrahedra](geometry/tetrahedra/README.md)

After directed cuts (90/17), the December 12 and December 15 four-section papers give bounds of 1800/341 and 540/103 respectively. The margins paper uses the December 15 version. The cyclic edge-cone paper compares both refinements.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-10 14:18:17.0642747-08:00 | `tetrahedral_enclosure.zip` | [The universal enclosure problem and the cube conjecture](geometry/tetrahedra/tetrahedral_enclosure/README.md) |
| 2026-12-10 14:18:51.4861287-08:00 | `circumscribed_tetrahedron.zip` | [Minimum-volume circumscribed tetrahedra](geometry/tetrahedra/circumscribed_tetrahedron/README.md) |
| 2026-12-10 14:48:07.6258710-08:00 | `tetrahedral_enclosure_improved.zip` | [Quantitative facet contact and opposite simplices](geometry/tetrahedra/tetrahedral_enclosure_improved/README.md) |
| 2026-12-10 14:52:48.1472593-08:00 | `tetrahedral_bound_improvement.zip` | [An explicit improvement below nine](geometry/tetrahedra/tetrahedral_bound_improvement/README.md) |
| 2026-12-10 15:11:52.2855842-08:00 | `tetrahedral_directional_bound.zip` | [Directional stability from three facet tilts](geometry/tetrahedra/tetrahedral_directional_bound/README.md) |
| 2026-12-10 15:18:59.2609710-08:00 | `tilted_star_enclosure.zip` | [Tilted star tetrahedra and support inequalities](geometry/tetrahedra/tilted_star_enclosure/README.md) |
| 2026-12-10 15:20:06.2378767-08:00 | `tetrahedral_refinement.zip` | [Four families of tilted enclosures](geometry/tetrahedra/tetrahedral_refinement/README.md) |
| 2026-12-10 15:48:32.5985101-08:00 | `tetrahedral_centroid_averaging.zip` | [Averaging near-minimal tetrahedra](geometry/tetrahedra/tetrahedral_centroid_averaging/README.md) |
| 2026-12-10 15:51:45.5861818-08:00 | `tetrahedral_star_contacts.zip` | [Averaging near-minimal star contacts](geometry/tetrahedra/tetrahedral_star_contacts/README.md) |
| 2026-12-10 16:43:45.0297750-08:00 | `tetrahedral_normal_skeleton.zip` | [Localization on the normal skeleton](geometry/tetrahedra/tetrahedral_normal_skeleton/README.md) |
| 2026-12-10 18:03:11.7866296-08:00 | `tetrahedral_mixed_area_competitors.zip` | [Competitors from mixed area measures](geometry/tetrahedra/tetrahedral_mixed_area_competitors/README.md) |
| 2026-12-10 18:27:05.9102619-08:00 | `tetrahedral_paired_excursions.zip` | [Paired excursions and star enclosures](geometry/tetrahedra/tetrahedral_paired_excursions/README.md) |
| 2026-12-10 18:27:29.9084083-08:00 | `tetrahedral_support_deficits.zip` | [Mixed-area support deficits](geometry/tetrahedra/tetrahedral_support_deficits/README.md) |
| 2026-12-10 18:48:58.5484702-08:00 | `tetrahedral_below_eight.zip` | [Contracted contacts and weighted corner sums](geometry/tetrahedra/tetrahedral_below_eight/README.md) |
| 2026-12-10 18:49:08.2708986-08:00 | `tetrahedral_balanced_contacts.zip` | [Balanced contacts below eight](geometry/tetrahedra/tetrahedral_balanced_contacts/README.md) |
| 2026-12-10 18:50:05.9505995-08:00 | `tetrahedral_weighted_cycles.zip` | [Weighted cycles of contacts](geometry/tetrahedra/tetrahedral_weighted_cycles/README.md) |
| 2026-12-10 20:00:33.6906374-08:00 | `tetrahedral_contact_refinement.zip` | [A quantitative contact depth gap](geometry/tetrahedra/tetrahedral_contact_refinement/README.md) |
| 2026-12-10 20:01:01.1194392-08:00 | `tetrahedral_complementary_pairs.zip` | [Complementary excursion splittings](geometry/tetrahedra/tetrahedral_complementary_pairs/README.md) |
| 2026-12-10 20:42:32.2155987-08:00 | `tetrahedral_reflected_budget.zip` | [Mixed-volume budgets on reflected faces](geometry/tetrahedra/tetrahedral_reflected_budget/README.md) |
| 2026-12-10 20:42:41.5983287-08:00 | `tetrahedral_retained_depth.zip` | [Retained depth and defect certificates](geometry/tetrahedra/tetrahedral_retained_depth/README.md) |
| 2026-12-10 21:41:47.5642777-08:00 | `tetrahedral_tangent_transfer.zip` | [Tangent-plane surplus and certificate transfer](geometry/tetrahedra/tetrahedral_tangent_transfer/README.md) |
| 2026-12-10 21:41:57.6549530-08:00 | `tetrahedral_support_compatibility.zip` | [Compatibility of supports and contacts](geometry/tetrahedra/tetrahedral_support_compatibility/README.md) |
| 2026-12-10 21:47:50.3145504-08:00 | `tetrahedral_tangent_refinement.zip` | [Tangent support at a coordinate minimum](geometry/tetrahedra/tetrahedral_tangent_refinement/README.md) |
| 2026-12-10 21:48:00.4566862-08:00 | `tetrahedral_support_coupling.zip` | [Support optimality and contact subdivision](geometry/tetrahedra/tetrahedral_support_coupling/README.md) |
| 2026-12-11 10:37:16.2180914-08:00 | `tetrahedral_shifted_contacts.zip` | [Weighted tangents and shifted contacts](geometry/tetrahedra/tetrahedral_shifted_contacts/README.md) |
| 2026-12-11 10:37:22.9861324-08:00 | `tetrahedral_reflected_contact_hulls.zip` | [Reflected contact hulls](geometry/tetrahedra/tetrahedral_reflected_contact_hulls/README.md) |
| 2026-12-11 10:38:24.5444046-08:00 | `tetrahedral_tilted_support.zip` | [Tilted product supports and effective excursions](geometry/tetrahedra/tilted_support/README.md) |
| 2026-12-11 11:19:16.9295334-08:00 | `tetrahedral_local_envelopes.zip` | [Local envelopes for tilted products](geometry/tetrahedra/tetrahedral_local_envelopes/README.md) |
| 2026-12-11 11:19:25.4458615-08:00 | `tetrahedral_tilted_variance.zip` | [Joint tilted-support inequalities](geometry/tetrahedra/tetrahedral_tilted_variance/README.md) |
| 2026-12-11 11:19:52.1579049-08:00 | `tetrahedral_tilted_variance(1).zip` | [Weighted tilted variance](geometry/tetrahedra/tetrahedral_tilted_variance_weighted/README.md) |
| 2026-12-11 11:49:11.6469505-08:00 | `tetrahedral_asymmetric_contacts.zip` | [Asymmetric tilted contacts](geometry/tetrahedra/tetrahedral_asymmetric_contacts/README.md) |
| 2026-12-11 11:49:50.3102380-08:00 | `tetrahedral_sharp_supports.zip` | [Quartic certificates for contact supports](geometry/tetrahedra/tetrahedral_sharp_supports/README.md) |
| 2026-12-11 11:53:06.6921855-08:00 | `tetrahedral_depth_caps.zip` | [Supporting depths and tilted products](geometry/tetrahedra/tetrahedral_depth_caps/README.md) |
| 2026-12-11 12:12:02.7872237-08:00 | `tetrahedral_convex_certificates.zip` | [Enriched convex contact certificates](geometry/tetrahedra/tetrahedral_convex_certificates/README.md) |
| 2026-12-11 12:21:55.8295960-08:00 | `tetrahedral_coupled_depths.zip` | [Coupling the depth caps](geometry/tetrahedra/tetrahedral_coupled_depths/README.md) |
| 2026-12-11 12:31:05.9167106-08:00 | `tetrahedral_depth_profiles.zip` | [Joint profiles of supporting depths](geometry/tetrahedra/tetrahedral_depth_profiles/README.md) |
| 2026-12-11 12:59:22.4082879-08:00 | `tetrahedral_cubic_amplification.zip` | [Cubic contact amplification](geometry/tetrahedra/tetrahedral_cubic_amplification/README.md) |
| 2026-12-11 13:14:32.9785240-08:00 | `tetrahedral_contact_floors.zip` | [Contact floors for supporting depths](geometry/tetrahedra/tetrahedral_contact_floors/README.md) |
| 2026-12-11 14:13:09.1831906-08:00 | `tetrahedral_gap_products.zip` | [Joint products of barycentric gaps](geometry/tetrahedra/tetrahedral_gap_products/README.md) |
| 2026-12-11 14:14:45.5451729-08:00 | `tetrahedral_two_depths.zip` | [The two largest supporting depths](geometry/tetrahedra/tetrahedral_two_depths/README.md) |
| 2026-12-11 14:15:05.6021510-08:00 | `tetrahedral_mixed_budgets.zip` | [Mixed support budgets](geometry/tetrahedra/tetrahedral_mixed_budgets/README.md) |
| 2026-12-11 15:12:05.9808973-08:00 | `tetrahedral_weighted_corners.zip` | [Weighted corners and second moments](geometry/tetrahedra/tetrahedral_weighted_corners/README.md) |
| 2026-12-11 15:54:00.0310871-08:00 | `tetrahedral_matching_variance.zip` | [Variance of matching averages](geometry/tetrahedra/tetrahedral_matching_variance/README.md) |
| 2026-12-11 16:37:56.0220850-08:00 | `tetrahedral_maximal_simplex.zip` | [Using a maximal inscribed simplex](geometry/tetrahedra/tetrahedral_maximal_simplex/README.md) |
| 2026-12-11 17:31:18.4780236-08:00 | `tetrahedral_signed_edges.zip` | [Signed edge weights](geometry/tetrahedra/tetrahedral_signed_edges/README.md) |
| 2026-12-11 18:45:01.6386194-08:00 | `tetrahedral_tangent_stars.zip` | [Tangent-weighted stars](geometry/tetrahedra/tetrahedral_tangent_stars/README.md) |
| 2026-12-11 19:43:26.8017907-08:00 | `tetrahedral_shape.zip` | [Eliminating scale at fixed shape](geometry/tetrahedra/tetrahedral_shape/README.md) |
| 2026-12-11 20:52:59.8557298-08:00 | `tetrahedral_stability.zip` | [Cube stability and cyclic symmetry](geometry/tetrahedra/tetrahedral_stability/README.md) |
| 2026-12-11 21:59:58.7011993-08:00 | `tetrahedral_projections.zip` | [Bodies with a parallelogram projection](geometry/tetrahedra/tetrahedral_projections/README.md) |
| 2026-12-11 22:39:24.5470418-08:00 | `tetrahedral_contact_planes.zip` | [Closing a tetrahedron with a contact plane](geometry/tetrahedra/tetrahedral_contact_planes/README.md) |
| 2026-12-11 23:07:01.7320246-08:00 | `tetrahedral_reflections.zip` | [Reflections and a bound below six](geometry/tetrahedra/tetrahedral_reflections/README.md) |
| 2026-12-12 07:59:09.1020561-08:00 | `tetrahedral_barriers.zip` | [Barriers to two enclosure methods](geometry/tetrahedra/tetrahedral_barriers/README.md) |
| 2026-12-12 07:59:31.8209353-08:00 | `tetrahedral_tilts.zip` | [Tilting the contact planes](geometry/tetrahedra/tetrahedral_tilts/README.md) |
| 2026-12-12 08:39:51.7814781-08:00 | `tetrahedral_areas.zip` | [Projected areas and mixed-volume increments](geometry/tetrahedra/tetrahedral_areas/README.md) |
| 2026-12-12 09:26:07.1421317-08:00 | `tetrahedral_tilted_reflections.zip` | [Tilted reflected stars and mixed-volume ceilings](geometry/tetrahedra/tetrahedral_tilted_reflections/README.md) |
| 2026-12-12 10:09:33.8779999-08:00 | `tetrahedral_endpoints.zip` | [Endpoint inequalities for projected supports](geometry/tetrahedra/tetrahedral_endpoints/README.md) |
| 2026-12-12 11:15:15.8467805-08:00 | `tetrahedral_signed_projections.zip` | [Signed endpoint displacements](geometry/tetrahedra/tetrahedral_signed_projections/README.md) |
| 2026-12-12 12:01:30.6423296-08:00 | `tetrahedral_adaptive_tilts.zip` | [Adaptive tilts and exposed faces](geometry/tetrahedra/tetrahedral_adaptive_tilts/README.md) |
| 2026-12-12 12:02:01.5332555-08:00 | `tetrahedral_profiles.zip` | [Facet-centroid profiles and limits of star tests](geometry/tetrahedra/tetrahedral_profiles/README.md) |
| 2026-12-12 12:45:04.3916057-08:00 | `tetrahedral_cycles.zip` | [Cycles of supporting planes](geometry/tetrahedra/tetrahedral_cycles/README.md) |
| 2026-12-12 15:04:46.7847111-08:00 | `tetrahedral_cuts.zip` | [Directed cuts and tetrahedral contact heights](geometry/tetrahedra/tetrahedral_cuts/README.md) |
| 2026-12-12 16:11:14.4791513-08:00 | `tetrahedral_four_sections.zip` | [Four sections of a convex body, December 12](geometry/tetrahedra/tetrahedral_four_sections_2026-12-12/README.md) |
| 2026-12-15 12:35:13.7760006-08:00 | `tetrahedral_four_sections (1).zip` | [Four sections of a convex body, December 15](geometry/tetrahedra/tetrahedral_four_sections_2026-12-15/README.md) |
| 2026-12-15 13:30:38.9131809-08:00 | `tetrahedral_margins.zip` | [Tighter margins for tetrahedral enclosure](geometry/tetrahedra/tetrahedral_margins/README.md) |
| 2026-12-15 18:04:17.8998525-08:00 | `tetrahedral_cyclic_cones.zip` | [Cyclic edge cones for tetrahedral enclosure](geometry/tetrahedra/tetrahedral_cyclic_cones/README.md) |

### [Shortest paths and rigid motion](geometry/convex-bodies/README.md)

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-11-25 13:08:49.6379201-08:00 | `computable_globe_2026-11-25.zip` | [Computable globes and noncomputable shortest paths](geometry/convex-bodies/computable_globe/README.md) |
| 2026-11-25 13:11:19.2673965-08:00 | `motionless_fit_2026-11-25.zip` | [Many fitting orientations without continuous motion](geometry/convex-bodies/motionless_fit/README.md) |

### [X-ray tomography of knots and links](geometry/tomography/README.md)

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-11-24 22:00:29.1759557-08:00 | `Novel theorem proposal (4).pdf` | [The indistinguishable knots theorem](geometry/tomography/indistinguishable_knots/README.md) |
| 2026-11-25 13:06:08.2002918-08:00 | `Prescribed_Xray_Directions.zip` | [Wires with prescribed X-ray directions](geometry/tomography/Prescribed_Xray_Directions/README.md) |
| 2026-11-25 13:07:27.3700393-08:00 | `indistinguishable_wires.zip` | [Knots with indistinguishable X-rays](geometry/tomography/indistinguishable_wires/README.md) |

### [Dissections and color patterns](geometry/discrete-geometry/README.md)

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-11-23 09:16:51.6160780-08:00 | `universal_bullseye_theorem_package.zip` | [The universal bullseye coloring](geometry/discrete-geometry/universal_bullseye/README.md) |
| 2026-12-03 20:31:28.3056624-08:00 | `oeis_a049021_paper_and_code.zip` | [Rectangular dissections and OEIS A049021](geometry/discrete-geometry/oeis_a049021_paper_and_code/README.md) |

### [Maps, paths and planar dust](geometry/maps-and-paths/README.md)

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-11-23 08:34:02.2242475-08:00 | `A globe can be flattened with no distortion at almost every point.pdf` | [A globe can be flattened with no distortion at almost every point](geometry/maps-and-paths/globe_flattening/README.md) |
| 2026-11-24 08:44:17.7974388-08:00 | `Propose Dust Theorem.pdf` | [The infinite-steering dust theorem](geometry/maps-and-paths/infinite_steering_dust/README.md) |
| 2026-11-24 08:58:29.8115710-08:00 | `Circular Bowl Theorem.pdf` | [The Circular Bowl Paradox](geometry/maps-and-paths/circular_bowl/README.md) |
| 2026-11-25 13:24:35.3979656-08:00 | `Novel counterintuitive geometric theorem - Claude.pdf` | [Two planar dusts and their obstructions to motion](geometry/maps-and-paths/planar_dust/README.md) |

## [Logic, order and algebra](logic-and-algebra/README.md)

### [Set theory, computability and linear orders](logic-and-algebra/foundations/README.md)

Both rational initial segment papers are dated December 10. The earlier ZIP uses a Ulam matrix argument and the second includes a Makefile. Their similar names conceal distinct manuscripts.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-10 11:42:15.2136512-08:00 | `rational_initial_segments.zip` | [Rational initial segments via the Ulam matrix](logic-and-algebra/foundations/rational_initial_segments_ulam/README.md) |
| 2026-12-10 11:45:22.6859267-08:00 | `rational_initial_segments (1).zip` | [Rational initial segments and endpoint exceptions](logic-and-algebra/foundations/rational_initial_segments/README.md) |
| 2026-12-12 09:16:06.6853287-08:00 | `beyond_zfc.zip` | [Real parameters beyond ZFC](logic-and-algebra/foundations/beyond_zfc/README.md) |
| 2026-12-12 10:48:12.2956215-08:00 | `jump_ideal_rigidity.zip` | [Rigidity of jump ideals](logic-and-algebra/foundations/jump_ideal_rigidity/README.md) |

### [Eventual domination and hyperoperators](logic-and-algebra/growth-orders/README.md)

Compare the two exponential treatments together, then the two tetration treatments. The higher-hyperoperator article was saved before the second tetration ZIP.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-02 21:08:00.4681121-08:00 | `exponential_domination_article.zip` | [Eventual domination of exponential polynomials](logic-and-algebra/growth-orders/exponential_domination_article/README.md) |
| 2026-12-02 21:18:46.8790522-08:00 | `constant-free-exponential-order.zip` | [Ordering constant-free exponential expressions](logic-and-algebra/growth-orders/constant-free-exponential-order/README.md) |
| 2026-12-02 21:23:00.7087189-08:00 | `tetration_domination_article.zip` | [Tetration, cofinality, and the ordinal ζ₀](logic-and-algebra/growth-orders/tetration_domination_article/README.md) |
| 2026-12-02 21:35:15.1833169-08:00 | `hyperoperators_domination_article.zip` | [Eventual domination across higher hyperoperators](logic-and-algebra/growth-orders/hyperoperators_domination_article/README.md) |
| 2026-12-03 08:56:25.8957426-08:00 | `tetration-eventual-domination.zip` | [Eventual domination of constant-free tetration expressions](logic-and-algebra/growth-orders/tetration-eventual-domination/README.md) |

### [Diophantine encodings of computation](logic-and-algebra/diophantine-computability/README.md)

The first paper models the rank and time of an event. The second models existence after each cutoff. The similar ZIP names denote different polynomial constructions.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-11-29 13:43:12.0046391-08:00 | `m26_diophantine.zip` | [Exact beep ranks and times for M26](logic-and-algebra/diophantine-computability/m26_diophantine/README.md) |
| 2026-11-29 13:44:18.5331215-08:00 | `m26_diophantine (1).zip` | [M26 and universal Diophantine solvability](logic-and-algebra/diophantine-computability/m26_diophantine_universal/README.md) |

## [Surreal numbers, surcomplex numbers and omnific integers](surreal-numbers/README.md)

### [Omnific integers and Hahn series](surreal-numbers/omnific-integers/README.md)

The archive times match the authors’ numbering I–V, from polynomial towers through refinement, common multiples, matrix groups and shear lengths.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-12 11:32:53.1339501-08:00 | `omnific_towers.zip` | [Polynomial towers in the omnific integers](surreal-numbers/omnific-integers/omnific_towers/README.md) |
| 2026-12-12 12:34:11.9416313-08:00 | `omnific_refinement.zip` | [Refinement and divisor classes in Hahn series](surreal-numbers/omnific-integers/omnific_refinement/README.md) |
| 2026-12-12 13:16:12.2939599-08:00 | `omnific_intersections.zip` | [Common multiples of omnific integers](surreal-numbers/omnific-integers/omnific_intersections/README.md) |
| 2026-12-12 14:05:20.5226988-08:00 | `omnific_matrix_groups.zip` | [Rank and quotients of omnific matrix groups](surreal-numbers/omnific-integers/omnific_matrix_groups/README.md) |
| 2026-12-12 14:41:00.3292571-08:00 | `omnific_lengths.zip` | [Shear lengths over the omnific integers](surreal-numbers/omnific-integers/omnific_lengths/README.md) |

### [Surreal and surcomplex distance geometry](surreal-numbers/distance-geometry/README.md)

The distance-graph, automatic rigidity and three-space papers form a trilogy in that order. The coloring paper falls between the last two timestamps and addresses a separate question.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-12 15:17:03.6698820-08:00 | `surcomplex_distance_graphs.zip` | [Recovering the surcomplex plane from distances](surreal-numbers/distance-geometry/surcomplex_distance_graphs/README.md) |
| 2026-12-12 15:54:18.4230889-08:00 | `surcomplex_rigidity.zip` | [Automatic rigidity of surcomplex distance graphs](surreal-numbers/distance-geometry/surcomplex_rigidity/README.md) |
| 2026-12-12 16:34:09.1185666-08:00 | `surcomplex_coloring.zip` | [Coloring the surcomplex plane at separated scales](surreal-numbers/distance-geometry/surcomplex_coloring/README.md) |
| 2026-12-12 18:27:25.1814918-08:00 | `surreal_space_rigidity.zip` | [Monomial distance rigidity in surreal three-space](surreal-numbers/distance-geometry/surreal_space_rigidity/README.md) |
| 2026-12-14 15:05:14.7774457-08:00 | `surcomplex_extensions.zip` | [Extending near-isometries of the surcomplex plane](surreal-numbers/distance-geometry/surcomplex_extensions/README.md) |

## [Combinatorics and probability](combinatorics-and-probability/README.md)

### [Combinatorial coefficient calculus](combinatorics-and-probability/coefficient-calculus/README.md)

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-14 14:20:57.1461364-08:00 | `combinatorial_coefficient_frontiers.zip` | [Touchard–Bell asymptotics and modular periods](combinatorics-and-probability/coefficient-calculus/combinatorial_coefficient_frontiers/README.md) |
| 2026-12-14 14:25:41.6502643-08:00 | `touchard_fibres.zip` | [Repeated values of Touchard polynomials](combinatorics-and-probability/coefficient-calculus/touchard_fibres/README.md) |
| 2026-12-14 14:28:08.0965308-08:00 | `coefficient_calculus_frontiers.zip` | [Finite errors in coefficient asymptotics](combinatorics-and-probability/coefficient-calculus/coefficient_calculus_frontiers/README.md) |
| 2026-12-14 14:29:23.4980935-08:00 | `effective_bell_calculus.zip` | [Effective bounds for Bell coefficients](combinatorics-and-probability/coefficient-calculus/effective_bell_calculus/README.md) |
| 2026-12-14 14:31:04.2156930-08:00 | `coefficient_refinements.zip` | [Factorization in combinatorial coefficient calculus](combinatorics-and-probability/coefficient-calculus/coefficient_refinements/README.md) |
| 2026-12-14 14:31:47.3460616-08:00 | `coefficient_calculus_extensions.zip` | [Rationality and certificates for implicit series](combinatorics-and-probability/coefficient-calculus/coefficient_calculus/README.md) |
| 2026-12-14 14:32:33.8098961-08:00 | `finite_defects_coefficient_calculus.zip` | [Finite defects in coefficient calculus](combinatorics-and-probability/coefficient-calculus/finite_defects_coefficient_calculus/README.md) |

### [Combinatorics of ordinal expressions](combinatorics-and-probability/ordinal-expressions/README.md)

Begin with the paper on equal expressions. The cascade studies random bracketings. Reconstruction cites the gaps and residues paper, and the fluctuations paper cites the cascade and reconstruction studies.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-12 10:55:43.0091484-08:00 | `ordinal_fibers.zip` | [When ordinal expressions agree](combinatorics-and-probability/ordinal-expressions/ordinal_fibers/README.md) |
| 2026-12-12 11:35:01.5337243-08:00 | `ordinal_cascade.zip` | [A golden-ratio cascade for ordinal powers](combinatorics-and-probability/ordinal-expressions/ordinal_cascade/README.md) |
| 2026-12-12 13:19:35.4531976-08:00 | `ordinal_spectra.zip` | [Gaps and residues in ordinal arithmetic](combinatorics-and-probability/ordinal-expressions/ordinal_spectra/README.md) |
| 2026-12-12 14:03:12.0755476-08:00 | `ordinal_reconstruction.zip` | [Reconstructing ordinal powers from multiplicities](combinatorics-and-probability/ordinal-expressions/ordinal_reconstruction/README.md) |
| 2026-12-12 14:34:45.6115309-08:00 | `ordinal_fluctuations.zip` | [Fluctuations and gaps for ordinal powers](combinatorics-and-probability/ordinal-expressions/ordinal_fluctuations/README.md) |

### [Spectra of oriented Cayley graphs](combinatorics-and-probability/cayley-graphs/README.md)

The conic paper focuses on the minimum. The companion paper asks about both the first and second attainable outdegrees.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-12-05 13:17:21.6071837-08:00 | `conic_cayley_research.zip` | [Conic rigidity in oriented Cayley graphs](combinatorics-and-probability/cayley-graphs/conic_cayley/README.md) |
| 2026-12-05 13:17:46.8290544-08:00 | `cayley-outdegrees.zip` | [The first two Cayley graph outdegrees](combinatorics-and-probability/cayley-graphs/cayley-outdegrees/README.md) |

### [Probability and statistical information](combinatorics-and-probability/probability/README.md)

| Modified (Pacific) | Original source | Study |
| --- | --- | --- |
| 2026-11-22 20:51:14.8037058-08:00 | `one_game_any_table.zip` | [One game, any table of favorites](combinatorics-and-probability/probability/one_game_any_table/README.md) |
| 2026-11-23 12:02:56.8728654-08:00 | `six-move-walk.zip` | [Forecasts for a six-move random walk](combinatorics-and-probability/probability/six-move-walk/README.md) |
| 2026-11-24 08:39:38.2266324-08:00 | `Propose tournament theorem.pdf` | [The programmable tournament paradox](combinatorics-and-probability/probability/programmable_tournament/README.md) |
| 2026-12-02 08:55:18.4942848-08:00 | `exact_degree_statistical_information (1).zip` | [Boolean degree and Fisher information](combinatorics-and-probability/probability/exact_degree_statistical_information/README.md) |
| 2026-12-03 10:51:56.8217113-08:00 | `exact_degree_statistical_information` | [Boolean degree and Fisher information](combinatorics-and-probability/probability/exact_degree_statistical_information/README.md) |

### [Union-closed families and Frankl’s conjecture](combinatorics-and-probability/union-closed-families/README.md)

The three-omission criterion leads to five-type obstructions and then to two parallel all-overlap studies. For the local lemma approach, read joint laws, lopsided certificates, deletion, deletion-repair and occupancy corrections in that order. Several ZIPs were saved within milliseconds of each other.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-11-25 15:10:19.4521316-08:00 | `union_closed_partial_results.zip` | [Nearly extremal triples and structured generators](combinatorics-and-probability/union-closed-families/union_closed/README.md) |
| 2026-11-25 15:10:43.5050778-08:00 | `union-closed-results.zip` | [Sharp thresholds for overlapping triples](combinatorics-and-probability/union-closed-families/union-closed-results/README.md) |
| 2026-11-25 15:12:54.6521536-08:00 | `union_closed_abundance.zip` | [Prescribed subsets, deletions and translates](combinatorics-and-probability/union-closed-families/union_closed_abundance/README.md) |
| 2026-11-25 15:29:57.1354996-08:00 | `union_closed_refinements_2026-11-25.zip` | [Finite entropy bounds away from chains](combinatorics-and-probability/union-closed-families/union_closed_refinements/README.md) |
| 2026-11-25 15:30:15.4856646-08:00 | `union_closed_entropy_2026_11_25.zip` | [The second entropy extremum](combinatorics-and-probability/union-closed-families/union_closed_entropy_2026_11_25/README.md) |
| 2026-11-25 15:30:36.5701233-08:00 | `union_closed_entropy_research_2026-11-25.zip` | [Entropy of repeated unions](combinatorics-and-probability/union-closed-families/union_closed_entropy/README.md) |
| 2026-11-25 16:06:59.1220008-08:00 | `union-closed-abundance.zip` | [Abundance for linear generator systems](combinatorics-and-probability/union-closed-families/union-closed-abundance/README.md) |
| 2026-11-25 16:06:59.1325468-08:00 | `union_closed_abundance_theorems.zip` | [Unions of projective lines and local abundance](combinatorics-and-probability/union-closed-families/union_closed_abundance_theorems/README.md) |
| 2026-11-25 16:06:59.1407372-08:00 | `union_closed_frequency_bounds.zip` | [Entropy stability and frequency thresholds](combinatorics-and-probability/union-closed-families/union_closed_frequency_bounds/README.md) |
| 2026-11-25 16:23:16.3928087-08:00 | `union_closed_extensions_2026-11-25(1).zip` | [Near-extremal local patterns and outside elements](combinatorics-and-probability/union-closed-families/union_closed_extensions_local/README.md) |
| 2026-11-25 16:23:16.4038105-08:00 | `union_closed_extensions_2026-11-25.zip` | [Regular generators and iterated union entropy](combinatorics-and-probability/union-closed-families/union_closed_extensions_2026-11-25/README.md) |
| 2026-11-25 16:23:16.4168118-08:00 | `union_closed_joint_laws_2026-11-25.zip` | [Joint laws of distinct unions](combinatorics-and-probability/union-closed-families/union_closed_joint_laws/README.md) |
| 2026-11-25 18:24:48.7749767-08:00 | `union_closed_advances_2026-11-25.zip` | [Ranked frequencies and finite-size bounds](combinatorics-and-probability/union-closed-families/union_closed_advances/README.md) |
| 2026-11-25 18:24:48.7810978-08:00 | `union_closed_cycle_certificates.zip` | [Cycle certificates in oriented graphs](combinatorics-and-probability/union-closed-families/union_closed_cycle_certificates/README.md) |
| 2026-11-25 18:24:48.7864532-08:00 | `union_closed_dense_core_2026-11-25.zip` | [Three omitted generators](combinatorics-and-probability/union-closed-families/union_closed_dense_core_2026-11-25/README.md) |
| 2026-11-25 18:24:48.7914274-08:00 | `union_closed_local_abundance.zip` | [Pointwise abundance at high girth](combinatorics-and-probability/union-closed-families/union_closed_local_abundance/README.md) |
| 2026-11-25 18:24:48.8013673-08:00 | `union_closed_marked_abundance.zip` | [Marked edges, deletion costs and translates](combinatorics-and-probability/union-closed-families/marked_abundance/README.md) |
| 2026-11-25 18:24:48.8083886-08:00 | `union_closed_partial_theorems_2026-11-25.zip` | [Degree-four certificates and incidence corrections](combinatorics-and-probability/union-closed-families/union_closed_partial_theorems/README.md) |
| 2026-11-25 18:24:48.8143169-08:00 | `union_closed_rank_transport_2026-11-25.zip` | [Rank transport and the third entropy extremum](combinatorics-and-probability/union-closed-families/union_closed_rank_transport_2026-11-25/README.md) |
| 2026-11-25 18:24:48.8435908-08:00 | `union_closed_structural_theorems.zip` | [Four structural approaches to abundance](combinatorics-and-probability/union-closed-families/union_closed_structural_theorems/README.md) |
| 2026-11-25 18:24:48.8489996-08:00 | `union_closed_substitution.zip` | [Substitution of local hypergraphs](combinatorics-and-probability/union-closed-families/union_closed_substitution/README.md) |
| 2026-11-25 18:24:48.8569967-08:00 | `union_closed_three_results.zip` | [Edges, private generators and a finite entropy bound](combinatorics-and-probability/union-closed-families/union_closed_three_results/README.md) |
| 2026-11-25 18:24:48.8656732-08:00 | `union_closed_trace_entropy_2026-11-25.zip` | [Trace-sensitive union multiplicities](combinatorics-and-probability/union-closed-families/union_closed_trace_entropy_2026-11-25/README.md) |
| 2026-11-25 18:24:48.8696711-08:00 | `union_closed_uniform_threshold_2026-11-25.zip` | [Complete uniform layers](combinatorics-and-probability/union-closed-families/union_closed_uniform_threshold/README.md) |
| 2026-11-25 18:37:21.6044180-08:00 | `union_closed_antichain_shadows_2026-11-25.zip` | [Antichain shadows and entropy envelopes](combinatorics-and-probability/union-closed-families/union_closed_antichain_shadows_2026-11-25/README.md) |
| 2026-11-25 18:37:21.6163089-08:00 | `union_closed_defective_substitution.zip` | [Defective generator substitutions](combinatorics-and-probability/union-closed-families/union_closed_defective_substitution/README.md) |
| 2026-11-25 18:37:21.6262735-08:00 | `union_closed_five_type_obstructions_2026-11-25.zip` | [Five-type obstructions and four omissions](combinatorics-and-probability/union-closed-families/union_closed_five_type_obstructions_2026-11-25/README.md) |
| 2026-11-25 18:37:21.6400026-08:00 | `union_closed_lopsided_certificates_2026-11-25.zip` | [Lopsided local certificates](combinatorics-and-probability/union-closed-families/uc_lopsided/README.md) |
| 2026-11-25 18:37:21.6492113-08:00 | `union_closed_redundant_core_2026-11-25.zip` | [Redundant incidence cores](combinatorics-and-probability/union-closed-families/union_closed_redundant_core/README.md) |
| 2026-11-25 18:37:21.6547537-08:00 | `union_closed_signature_interfaces_2026-11-25.zip` | [Separating signatures on generator cores](combinatorics-and-probability/union-closed-families/union_closed_signature_interfaces/README.md) |
| 2026-11-25 19:22:30.8995594-08:00 | `union_closed_boundary_incidence_2026-11-25.zip` | [Boundary incidence and proper traces](combinatorics-and-probability/union-closed-families/uc_join_profile/README.md) |
| 2026-11-25 19:22:30.9062980-08:00 | `union_closed_capped_symmetry_2026-11-25.zip` | [Symmetric blocks with capped profiles](combinatorics-and-probability/union-closed-families/union_closed_capped_symmetry_2026-11-25/README.md) |
| 2026-11-25 19:22:30.9131785-08:00 | `union_closed_clique_deletion_2026-11-25.zip` | [Clique covers and deletion messages](combinatorics-and-probability/union-closed-families/union_closed_clique_deletion_2026-11-25/README.md) |
| 2026-11-25 19:22:30.9214587-08:00 | `union_closed_deletion_certificates_2026-11-25.zip` | [Deletion certificates for linear systems](combinatorics-and-probability/union-closed-families/uc_deletion_certificates/README.md) |
| 2026-11-25 19:22:30.9299421-08:00 | `union_closed_deletion_repair_2026-11-25.zip` | [Repairing a deleted trace](combinatorics-and-probability/union-closed-families/uc_deletion_repair/README.md) |
| 2026-11-25 19:22:30.9352844-08:00 | `union_closed_exact_obstruction_theorems_2026-11-25.zip` | [Linear obstruction sizes and Helly certificates](combinatorics-and-probability/union-closed-families/union_closed_exact_obstruction_theorems_2026-11-25/README.md) |
| 2026-11-25 19:22:30.9402855-08:00 | `union_closed_exchange_repair_2026-11-25.zip` | [Exchange multiplicities and local repairs](combinatorics-and-probability/union-closed-families/union_closed_exchange_repair_2026-11-25/README.md) |
| 2026-11-25 19:22:30.9493025-08:00 | `union_closed_flexible_interfaces.zip` | [Flexible interfaces with exterior supports](combinatorics-and-probability/union-closed-families/union_closed_flexible_interfaces/README.md) |
| 2026-11-25 19:22:30.9553055-08:00 | `union_closed_occupancy_certificates_2026-11-25.zip` | [Occupancy corrections to deletion bounds](combinatorics-and-probability/union-closed-families/union_closed_occupancy/README.md) |
| 2026-11-25 19:22:30.9614308-08:00 | `union_closed_sharp_trace_obstructions_2026-11-25.zip` | [Trace obstructions at arbitrary overlap](combinatorics-and-probability/union-closed-families/union_closed_sharp_trace_obstructions_2026-11-25/README.md) |
| 2026-11-25 19:22:30.9670104-08:00 | `union_closed_transversal_bounds.zip` | [Sharp transversal bounds for local abundance](combinatorics-and-probability/union-closed-families/union_closed_transversal/README.md) |
| 2026-11-25 19:22:30.9730334-08:00 | `union_closed_transversal_flow_2026-11-25.zip` | [Complete multipartite transversals](combinatorics-and-probability/union-closed-families/union_closed_transversal_flow_2026-11-25/README.md) |

### [Universal integer and rational sequences](combinatorics-and-probability/universal-sequences/README.md)

For integer sequences, start with the reflection construction. The signed-pattern and polynomial reports consider different transformations. Turn to the last paper for sums and products on the positive rationals.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-11-24 17:00:21.3751037-08:00 | `Novel Theorem Proposal (2).pdf` | [The indestructible enumeration theorem](combinatorics-and-probability/universal-sequences/indestructible_enumeration/README.md) |
| 2026-11-24 17:34:42.0483612-08:00 | `Novel Theorem Proposal (3).pdf` | [The universal arithmetic sequence theorem](combinatorics-and-probability/universal-sequences/universal_arithmetic_sequence/README.md) |
| 2026-11-24 17:36:05.4787459-08:00 | `Polynomial Proof Sequence Theorem.pdf` | [The polynomial-proof sequence theorem](combinatorics-and-probability/universal-sequences/polynomial_proof_sequence/README.md) |
| 2026-11-24 18:22:37.8673005-08:00 | `Universal Integer Sequence Theorem.pdf` | [The universal integer sequence theorem](combinatorics-and-probability/universal-sequences/universal_integer_sequence/README.md) |
| 2026-11-24 18:23:42.3170413-08:00 | `Infinite Reusable Sequence Theorem.pdf` | [The infinitely reusable sequence theorem](combinatorics-and-probability/universal-sequences/reusable_rational_sequence/README.md) |
| 2026-11-24 18:24:49.9531030-08:00 | `Integer Sequence Theorem.pdf` | [The integer sequence that survives arithmetic](combinatorics-and-probability/universal-sequences/integer_sequence_arithmetic/README.md) |

## [Physics](physics/README.md)

### [Newtonian dynamics and gravitational fields](physics/classical-mechanics/README.md)

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-11-24 09:06:36.4132156-08:00 | `Novel theorem proposal.pdf` | [The inescapable landscape paradox](physics/classical-mechanics/inescapable_landscape/README.md) |
| 2026-11-24 09:08:32.2622335-08:00 | `Gravity Machine Theorem.pdf` | [The arbitrarily light gravity machine theorem](physics/classical-mechanics/light_gravity_machine/README.md) |

### [Null-cone quantum gravity](physics/null-cone-gravity/README.md)

Start with the shell and electric-flux papers for specific examples. The two similarly named extensions develop distinct models of matter, continuation and information transfer.

| Modified (Pacific) | Original file | Study |
| --- | --- | --- |
| 2026-11-27 15:05:29.2580972-08:00 | `null-cone-gravity-extensions.zip` | [Collapse clocks and regular spherical cores](physics/null-cone-gravity/null-cone-gravity-extensions/README.md) |
| 2026-11-27 15:06:13.0592359-08:00 | `null_cone_electric_flux.zip` | [Electric flux on a finite null region](physics/null-cone-gravity/null_cone_electric_flux/README.md) |
| 2026-11-27 15:27:19.6084378-08:00 | `null_cone_gravity_extension.zip` | [Matter and interior continuation on null cones](physics/null-cone-gravity/null_cone_gravity_extension/README.md) |
| 2026-11-27 15:27:51.9496610-08:00 | `null_cone_gravity_extension(1).zip` | [Causal continuation and radiation in null-cone gravity](physics/null-cone-gravity/null_cone_gravity_extension_causal/README.md) |
