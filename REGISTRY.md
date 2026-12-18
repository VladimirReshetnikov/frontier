# Research archive registry

[Library](README.md) · [All subjects in chronological order, TSV](archives.tsv)

The registry indexes 866 sources in 979 source-backed research directories. Each row represents one ZIP, unpacked package folder or standalone PDF. Search for its exact name, a research term or a report title. For a mixed source, the study column links each independent paper and the shared material. The source appears once under the principal paper’s topic. The [paper index](source-manifests/bundle-papers.tsv) gives every destination and the [member map](source-manifests/bundle-files.tsv) locates the underlying files. Several sources may contribute to a single paper. Topic headings open reading lists with links to the papers and their LaTeX sources.

Within each topic the rows run from oldest to newest by the supplied file or package folder modification time, captured before filing. Timestamps include the Pacific offset and all seven fractional digits. The [TSV](archives.tsv) also records UTC, the source Git tag, SHA-256, member count and destination.

A file timestamp can differ from the writing date. Reading notes distinguish documented continuations from parallel studies. The two versions of *Four sections of a convex body*, for instance, share one reading copy under [enclosing tetrahedra](geometry/tetrahedra/README.md) and retain separate source entries.

For unpacked folders the timestamp is the directory modification time. The [source manifests](source-manifests/README.md) record the original paths in the tagged snapshot, the individual file dates and hashes, and how to reproduce the folder digest. These dates can reflect extraction or copying. Use the topic notes for the mathematical reading order.

Standalone PDF entries link to both the original export and a reconstructed TeX source. The file count in the TSV is one for these entries. ZIP counts cover the original extracted members. The initial snapshot stores originals at its root. Later batches keep their originals under `incoming/` in the recorded Git tag.

Papers written directly in the repository have a [separate index](source-manifests/native-papers.tsv). Git records their versions. They have no incoming archive timestamp.

## [Complexity theory and algorithms](complexity-theory/README.md)

### [Computation and information](complexity-theory/computation-and-information/README.md)

#### [Boolean and arithmetic circuits](complexity-theory/computation-and-information/circuits/README.md)

For identity testing, compare the permanent input in characteristic zero with the Hamiltonian-cycle input in small characteristic. The equal-gcd article shares a package with the circuit lower bound. Its main question is combinatorial.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:31.8097425-08:00 | `numerical_hardness_and_spin_currents_2026-12-01` | [Study 267 · Border hardness and numerical anti-concentration](complexity-theory/computation-and-information/circuits/numerical-border-hardness/README.md) · [Sharp kinetic energy with matrix currents](physics/fermionic-currents/nonabelian-spin-currents/README.md) · [Shared material](source-manifests/bundles/numerical_hardness_and_spin_currents_2026-12-01/README.md) |
| 2026-12-03 10:51:56.6565068-08:00 | `ai_theorem_consequences_2026-12-01` | [Study 41 · Clause-sensitive SAT and a circuit lower bound](complexity-theory/computation-and-information/circuits/clause-sensitive-circuit-bounds/README.md) · [Study 42 · Equal pairwise gcds and the sunflower base](ramsey-theory/equal-gcd-ramsey/equal-gcd-sunflowers/README.md) · [Shared material](source-manifests/bundles/ai_theorem_consequences_2026-12-01/README.md) |
| 2026-12-03 10:51:56.7471982-08:00 | `asymptotic_complexity_research_2026-12-02_2` | [Study 43 · Exact smooth circuits on positive-measure sets](complexity-theory/computation-and-information/circuits/smoothness-separation/README.md) · [Study 55 · Serial replay and switching costs](complexity-theory/computation-and-information/models-and-reductions/random_access_space_2026-12-02/serial-memory-checks/README.md) · [Study 164 · A parity law for tensor contraction](complexity-theory/tensors/networks/tensor-contraction-parity/README.md) · [Shared material](source-manifests/bundles/asymptotic_complexity_research_2026-12-02_2/README.md) |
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

#### [Counting and lower bounds for dense circuits](complexity-theory/computation-and-information/cnf-counting/README.md)

The dense CNF reduction prices long clauses. Mixed gates, bounded ambiguity and finite spectra give different extensions. For contraction by incidence blocks see study 18.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:56.6951464-08:00 | `ambiguity_gate_complexity` | [Existential gates with bounded ambiguity](complexity-theory/computation-and-information/cnf-counting/ambiguity_gate_complexity/README.md) |
| 2026-12-03 10:51:56.7914866-08:00 | `dense_cnf_gate_complexity` | [Counting circuits with dense CNF gates](complexity-theory/computation-and-information/cnf-counting/dense_cnf_gate_complexity/README.md) |
| 2026-12-03 10:51:56.8067942-08:00 | `dense_mixed_circuit_research` | [Dense mixed circuits with modular readouts](complexity-theory/computation-and-information/cnf-counting/dense_mixed_circuit_research/README.md) |
| 2026-12-03 10:51:56.8535261-08:00 | `finite_spectrum_circuit_bounds` | [Finite spectra in counting and quantum circuits](complexity-theory/computation-and-information/cnf-counting/finite_spectrum_circuit_bounds/README.md) |
| 2026-12-03 10:51:57.2531488-08:00 | `dense_counting_interactive_proofs_2026-12-02` | [Interactive proofs for dense model counting](complexity-theory/computation-and-information/cnf-counting/dense_counting_interactive_proofs_2026-12-02/README.md) |
| 2026-12-03 10:51:57.6414836-08:00 | `weighted_counting_transfer` | [Signed rational counting with dense hard clauses](complexity-theory/computation-and-information/cnf-counting/weighted_counting_transfer/README.md) |

#### [Automata, search and proof systems](complexity-theory/computation-and-information/models-and-reductions/README.md)

For sum-check see the transcript examples in Section 3 and the linear readout bounds in Section 5.
Compare the serial replay and paging simulations. The word segmentation results in study 57 complement the fixed-alphabet simulation in study 31.
Study 265 answers the fixed-square question left in Study 57 and sharpens its binary Kleene-star rate. Compare Studies 31 and 264 for exact encodings versus ambiguity on unrestricted input. The binary-cycle construction below isolates the effect of adding one transition.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:57.8670662-08:00 | `model_checking_tropical_shapley_apsp_2026-12-01` | [Model checking, tropical systems and shortest paths](complexity-theory/computation-and-information/models-and-reductions/model_checking_tropical_shapley_apsp_2026-12-01/README.md) |
| 2026-12-03 10:51:57.9580574-08:00 | `random_access_space_2026-12-02` | [Space simulation by paging random access](complexity-theory/computation-and-information/models-and-reductions/random_access_space_2026-12-02/README.md) |
| 2026-12-05 13:39:49.5791565-08:00 | `unitarity-and-sumcheck.zip` | [Two-qubit test of sum-check derandomization](complexity-theory/computation-and-information/models-and-reductions/unitarity_and_sumcheck/README.md) |
| 2026-12-05 13:40:47.9554269-08:00 | `unitarity_and_sumcheck.zip` | [Three-qubit tests of sum-check recurrences](complexity-theory/computation-and-information/models-and-reductions/unitarity_and_sumcheck/README.md) |
| 2026-12-14 16:53:08.5167492-08:00 | `tfnp_equilibria_oracle_lp.zip` | [Total search, Nash equilibria, and oracle optimization](complexity-theory/computation-and-information/models-and-reductions/tfnp_equilibria_oracle_lp/README.md) |
| 2026-12-14 17:38:55.0438402-08:00 | `automata_logspace_nc_pit.zip` | [Two-way automata and logspace identity testing](complexity-theory/computation-and-information/models-and-reductions/automata_logspace_nc_pit/README.md) |
| 2026-12-16 06:32:58.5998590-08:00 | `word_segmentation.zip` | [Two-way state costs of word segmentation](complexity-theory/computation-and-information/models-and-reductions/word_segmentation/README.md) |
| 2026-12-16 07:26:43.1508687-08:00 | `two_way_ambiguity.zip` | [Study 264 · Ambiguity versus states in two-way automata](complexity-theory/computation-and-information/models-and-reductions/two_way_ambiguity/README.md) |
| 2026-12-16 08:27:27.6299129-08:00 | `hidden_cuts.zip` | [Study 265 · Fixed powers, Kleene star and hidden positions](complexity-theory/computation-and-information/models-and-reductions/hidden_cuts/README.md) |
| 2026-12-16 10:08:15.8916663-08:00 | `entropy_pressure.zip` | [Study 317 · Computing entropy rates and matrix pressure](complexity-theory/computation-and-information/models-and-reductions/entropy_pressure/README.md) |

#### [Channel inference and population recovery](complexity-theory/computation-and-information/population-recovery/README.md)

The grouped deletion model leads to the spectral-trace estimate for product channels. The inverse-Fisher and noisy-channel papers then obtain parallel high-accuracy refinements. Their accuracy ranges and examples differ.
For integer unmixing, start with recovery from the covariance, then compare clean Gaussian samples and contaminated observations. The robust sample guarantee makes no polynomial-time claim. Study 69 and the one-bit information paper ask distinct questions about a common noise source.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:56.7743471-08:00 | `deletion_population_research` | [Grouped deletion traces and population recovery](complexity-theory/computation-and-information/population-recovery/deletion_population_research/README.md) |
| 2026-12-03 10:51:56.9944885-08:00 | `spectral_population_recovery_2026-12-02` | [Spectral trace for noisy product observations](complexity-theory/computation-and-information/population-recovery/spectral_population_recovery_2026-12-02/README.md) |
| 2026-12-03 12:39:35.9430009-08:00 | `binary_information_channels_2026-12-03` | [Information in a binary channel summary](complexity-theory/computation-and-information/population-recovery/binary_information_channels_2026-12-03/README.md) |
| 2026-12-03 12:50:20.2366398-08:00 | `inverse_fisher_population_recovery_2026-12-03` | [Inverse Fisher geometry of population recovery](complexity-theory/computation-and-information/population-recovery/inverse_fisher_population_recovery_2026-12-03/README.md) |
| 2026-12-03 12:50:20.2677845-08:00 | `noisy_channel_minimax_2026-12-03` | [Minimax learning through noisy channels](complexity-theory/computation-and-information/population-recovery/noisy_channel_minimax_2026-12-03/README.md) |

#### [Queries, testing and Boolean degree](complexity-theory/computation-and-information/query-complexity/README.md)

The coin paper uses qualitative violations of the square-root degree bound. The Fourier paper gives a quantitative two-parameter violation.
Distinguish recovering ranks from subfield queries from learning about a permutation through an irreducible representation.

Start with alternating matrices and scalar pairings. The tensor and polynomial extension keeps the third-order logarithmic correction and explains when translation symmetry in the noise prevents recovery.

For noisy recovery, compare scalar pairings with higher-degree evaluations before studying symmetry-breaking rescalings. The Euler-packet and rank papers ask how much information remains after adaptive queries.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:56.7592008-08:00 | `coin_degree_research` | [Coin discrimination by exact real degree](complexity-theory/computation-and-information/query-complexity/coin_degree_research/README.md) |
| 2026-12-03 10:51:56.8875477-08:00 | `normalization_query_phase_diagram_2026-12-01` | [Query exponents for log-concave normalization](complexity-theory/computation-and-information/query-complexity/normalization_query_phase_diagram_2026-12-01/README.md) |
| 2026-12-03 10:51:56.9140871-08:00 | `ordered_matrix_testing` | [One-sided testing of ordered matrices](complexity-theory/computation-and-information/query-complexity/ordered_matrix_testing/README.md) |
| 2026-12-03 10:51:56.9645637-08:00 | `quantitative_fourier_degree_research` | [First-level Fourier sums at bounded degree](complexity-theory/computation-and-information/query-complexity/quantitative_fourier_degree_research/README.md) |
| 2026-12-03 12:39:35.9510136-08:00 | `ising_query_phase_transition_2026-12-03` | [Label queries for Ising sampling on trees](complexity-theory/computation-and-information/query-complexity/ising_query_phase_transition_2026-12-03/README.md) |
| 2026-12-16 09:18:57.9094016-08:00 | `noisy_pairings_2026-11-28.zip` | [Study 307 · Noisy alternating pairings and graph recovery](complexity-theory/computation-and-information/query-complexity/optimal_noisy_tensor_polynomial_recovery/README.md) |
| 2026-12-16 09:18:57.9114061-08:00 | `optimal_noisy_tensor_polynomial_recovery.zip` | [Study 308 · Optimal noisy tensor and polynomial evaluations](complexity-theory/computation-and-information/query-complexity/optimal_noisy_tensor_polynomial_recovery/README.md) |

#### [Sign-rank of projective incidence](complexity-theory/computation-and-information/sign-rank/README.md)

The extension-field paper explicitly builds on the projective-incidence paper and treats the exponent gap in even dimensions.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:56.9495568-08:00 | `projective_signrank_2026-12-02` | [Sign-rank of projective incidence](complexity-theory/computation-and-information/sign-rank/projective_signrank_2026-12-02/README.md) |
| 2026-12-03 10:51:56.9788865-08:00 | `signrank_extension_fields_2026-12-02` | [Projective incidence over extension fields](complexity-theory/computation-and-information/sign-rank/signrank_extension_fields_2026-12-02/README.md) |

### [Algebra and transforms](complexity-theory/algebra-and-transforms/README.md)

#### [Algebra multiplication and quivers](complexity-theory/algebra-and-transforms/algebra-multiplication/README.md)

For incidence products read the general poset paper before the Boolean improvement. For quivers, the longest-path law leads to two parallel instance analyses using masks and potentials. The budgeted paper uses both. Study 362 develops Ore operator multiplication and order bases. Compare the independent approximant construction in Study 363 under matrix products.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:58.4312206-08:00 | `asymptotic_complexity_research_2026-12-02` | [Study 83 · Arithmetic cost of one cubic coefficient](complexity-theory/algebra-and-transforms/fourier-algorithms/scalar-cubic-coefficients/README.md) · [Study 97 · Hard products with easy one-element calculus](complexity-theory/algebra-and-transforms/algebra-multiplication/local-algebra-products/README.md) · [Study 105 · Sparse two-local Hamiltonians without degree bounds](complexity-theory/algebra-and-transforms/quantum-computation/sparse-quantum-energies/README.md) · [Shared material](source-manifests/bundles/asymptotic_complexity_research_2026-12-02/README.md) |
| 2026-12-03 10:51:58.4451021-08:00 | `boolean_incidence_improvement` | [Adaptive Boolean incidence multiplication](complexity-theory/algebra-and-transforms/algebra-multiplication/boolean_incidence_improvement/README.md) |
| 2026-12-03 10:51:58.4935917-08:00 | `incidence_complexity` | [Incidence products on product posets](complexity-theory/algebra-and-transforms/algebra-multiplication/incidence_complexity/README.md) |
| 2026-12-03 10:51:58.5151919-08:00 | `path_algebra_complexity_2026-12-02` | [A longest-path law for acyclic quivers](complexity-theory/algebra-and-transforms/algebra-multiplication/path_algebra_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:58.5272371-08:00 | `path_algebra_instance_law` | [Reversing the path-algebra block decomposition](complexity-theory/algebra-and-transforms/algebra-multiplication/path_algebra_instance_law/README.md) |
| 2026-12-03 10:51:58.5498849-08:00 | `path_algebra_instance_law_2` | [Instance bounds from a path potential](complexity-theory/algebra-and-transforms/algebra-multiplication/path_algebra_instance_law_2/README.md) |
| 2026-12-03 10:51:58.5851152-08:00 | `proveit_complexity_results_2026-12-02` | [Study 98 · Multiplication beyond a semisimple quotient](complexity-theory/algebra-and-transforms/algebra-multiplication/radical-batch-profiles/README.md) · [Study 193 · Degree-constrained directed spanning forests](complexity-theory/counting/graph-algorithms/forest-degree-profiles/README.md) · [Shared material](source-manifests/bundles/proveit_complexity_results_2026-12-02/README.md) |
| 2026-12-03 10:51:59.0346050-08:00 | `gorenstein_tensor_complexity_2026-12-02` | [Universal rank in local Gorenstein algebras](complexity-theory/algebra-and-transforms/algebra-multiplication/gorenstein_tensor_complexity_2026-12-02/README.md) |
| 2026-12-03 11:34:34.6512629-08:00 | `budgeted_tensor_sum_quiver_complexity_2026-12-03` | [Budgeted products and quiver layers](complexity-theory/algebra-and-transforms/algebra-multiplication/budgeted_tensor_sum_quiver_complexity_2026-12-03/README.md) |
| 2026-12-03 12:39:35.9600632-08:00 | `symmetric_operator_complexity_2026-12-03` | [Permutation-invariant operator multiplication](complexity-theory/algebra-and-transforms/algebra-multiplication/symmetric_operator_complexity_2026-12-03/README.md) |
| 2026-12-16 12:42:11.1666395-08:00 | `ore_holonomic_pade_complexity.zip` | [Study 362 · Ore products, holonomic recurrences and Hermite–Padé bases](complexity-theory/algebra-and-transforms/algebra-multiplication/ore_holonomic_pade_complexity/README.md) |

#### [Computational number theory and lattice algorithms](complexity-theory/algebra-and-transforms/computational-number-theory/README.md)

The integral Gram problem fixes the number of additional rows. The sums-of-squares paper allows unrestricted row count. The finite-field construction separates the cost of factoring over a prime field from the cost of constructing an extension.
For imaginary quadratic class groups, follow the deterministic one-fifth exponent, the smooth-form estimate and the relation method. The structure and certificate studies share a proof of injectivity. For the distribution of class numbers see the number-fields guide.

Compare conductor recovery from noisy magnitudes with sparse character mixtures. Both prime sampling results invoke Dirichlet GRH. The p-adic root test uses a short window of moments for fixed support.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:53.3702701-08:00 | `class_group_certificates_2026-12-02` | [Study 275 · Class group certificates and relations among specified classes](complexity-theory/algebra-and-transforms/computational-number-theory/class_group_certificates_2026-12-02/README.md) |
| 2026-12-03 10:51:53.3879836-08:00 | `class_group_structure_2026-12-02` | [Study 276 · Determining a class group without assuming generation](complexity-theory/algebra-and-transforms/computational-number-theory/class_group_certificates_2026-12-02/README.md) |
| 2026-12-03 10:51:53.4020498-08:00 | `class_numbers_2026-12-02` | [Study 277 · A deterministic one-fifth exponent for imaginary quadratic class numbers](complexity-theory/algebra-and-transforms/computational-number-theory/class_numbers_2026-12-02/README.md) |
| 2026-12-03 10:51:53.5043678-08:00 | `smooth_forms_class_numbers_2026-12-02` | [Study 278 · Smooth forms and the sharper subexponential class-number bound](complexity-theory/algebra-and-transforms/computational-number-theory/smooth_forms_class_numbers_2026-12-02/README.md) |
| 2026-12-03 10:51:53.5484397-08:00 | `subexp_class_numbers_2026-12-02` | [Study 279 · Subexponential class numbers from a relation lattice](complexity-theory/algebra-and-transforms/computational-number-theory/smooth_forms_class_numbers_2026-12-02/README.md) |
| 2026-12-03 10:51:55.7726609-08:00 | `deterministic_roots_2026-12-02` | [Batched nonresidue search for square and cube roots](complexity-theory/algebra-and-transforms/computational-number-theory/deterministic_roots_2026-12-02/README.md) |
| 2026-12-03 10:51:55.7861775-08:00 | `finite_fields_deterministic_2026-12-02` | [Building finite fields from prime-field factoring](complexity-theory/algebra-and-transforms/computational-number-theory/finite_fields_deterministic_2026-12-02/README.md) |
| 2026-12-03 10:51:55.8542512-08:00 | `gram_and_transport_research_2026-11-30` | [Study 72 · Truncation in simultaneous Euclidean couplings](analysis/optimal-transport/truncated-simultaneous-coupling/README.md) · [Study 76 · Integral Gram factors and minimum length](complexity-theory/algebra-and-transforms/computational-number-theory/integral-gram-factors/README.md) · [Shared material](source-manifests/bundles/gram_and_transport_research_2026-11-30/README.md) |
| 2026-12-03 10:51:55.8745649-08:00 | `integer_poly_factoring_2026-12-02` | [Recombining factors of integer polynomials](complexity-theory/algebra-and-transforms/computational-number-theory/integer_poly_factoring_2026-12-02/README.md) |
| 2026-12-03 10:51:55.9075743-08:00 | `integral_sums_of_squares_research` | [Integral sums of squares with unrestricted row count](complexity-theory/algebra-and-transforms/computational-number-theory/integral_sums_of_squares_research/README.md) |
| 2026-12-03 10:51:55.9326468-08:00 | `prime_pattern_complexity` | [Counting prime patterns and large prime factors](complexity-theory/algebra-and-transforms/computational-number-theory/prime_pattern_complexity/README.md) |
| 2026-12-15 18:48:55.4806472-08:00 | `post2026_algebraic_complexity_monograph.zip` | [Algebraic and number-theoretic complexity](complexity-theory/algebra-and-transforms/computational-number-theory/post2026_algebraic_complexity_monograph/README.md) |
| 2026-12-15 18:52:00.0312182-08:00 | `exact_lattice_count.zip` | [Exact lattice counts via dual characters](complexity-theory/algebra-and-transforms/computational-number-theory/exact_lattice_count/README.md) |

#### [Discrete logarithms](complexity-theory/algebra-and-transforms/discrete-logarithms/README.md)

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:55.4169294-08:00 | `generic_information_law` | [Study 282 · Optimal generic information from discrete logarithms](complexity-theory/algebra-and-transforms/discrete-logarithms/generic_information_law/README.md) |
| 2026-12-15 13:36:57.9316908-08:00 | `hexagon-source.zip` | [Discrete logarithms on elliptic curves](complexity-theory/algebra-and-transforms/discrete-logarithms/hexagon-source/README.md) |
| 2026-12-15 13:41:11.5974981-08:00 | `binary-logarithms-source.zip` | [Discrete logarithms in binary fields](complexity-theory/algebra-and-transforms/discrete-logarithms/binary-logarithms/README.md) |

#### [Fourier algorithms and convolution](complexity-theory/algebra-and-transforms/fourier-algorithms/README.md)

For unrestricted batches see the [group transform paper](source-manifests/bundles/complexity_results/README.md). For the Bruhat construction see [rank-one groups](complexity-theory/algebra-and-transforms/fourier-algorithms/fourier_extensions/README.md).
The parabolic transform paper (88) takes up the rank-two problem discussed in study 09. The perfect centerless construction strengthens the characteristic separation for convolution.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:56.4260278-08:00 | `proveit_complexity_2026-12-02` | [Study 82 · A return probability on binary Heisenberg groups](complexity-theory/algebra-and-transforms/fourier-algorithms/heisenberg-return-probabilities/README.md) · [Study 259 · Exact quadratic regularization paths](complexity-theory/games-and-optimization/optimization/quadratic-regularization-paths/README.md) · [Shared material](source-manifests/bundles/proveit_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:57.8318402-08:00 | `gaussian_convolution_latency` | [Exact Gaussian convolution with bounded delay](complexity-theory/algebra-and-transforms/fourier-algorithms/gaussian_convolution_latency/README.md) |
| 2026-12-03 10:51:58.4550657-08:00 | `characteristic_convolution` | [Characteristic gaps in nonabelian convolution](complexity-theory/algebra-and-transforms/fourier-algorithms/characteristic_convolution/README.md) |
| 2026-12-03 10:51:58.4834694-08:00 | `hidden_complexity_2026-12-02` | [Hidden returns, star comparisons and twisted convolution](complexity-theory/algebra-and-transforms/fourier-algorithms/hidden_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:58.5062093-08:00 | `nonabelian_convolution_complexity` | [Entropy and rare blocks in nonabelian convolution](complexity-theory/algebra-and-transforms/fourier-algorithms/nonabelian_convolution_complexity/README.md) |
| 2026-12-03 10:51:58.5635030-08:00 | `perfect_centerless_complexity_2026-12-02` | [Characteristic gaps in perfect centerless groups](complexity-theory/algebra-and-transforms/fourier-algorithms/perfect_centerless_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:58.6026530-08:00 | `subset_transform_complexity_2026-12-01` | [Subset convolution and component polynomials](complexity-theory/algebra-and-transforms/fourier-algorithms/subset_transform_complexity_2026-12-01/README.md) |
| 2026-12-03 10:51:58.9875048-08:00 | `binary_kernel_complexity` | [Binary tensor-product transforms](complexity-theory/algebra-and-transforms/fourier-algorithms/binary_kernel_complexity/README.md) |
| 2026-12-13 16:15:10.6392733-08:00 | `summary_complexity.zip` | [Precomputed summaries for grouped Fourier transforms](complexity-theory/algebra-and-transforms/fourier-algorithms/summary_complexity/README.md) |
| 2026-12-14 17:00:45.3462917-08:00 | `fourier_depth.zip` | [Logarithmic-depth Fourier circuits over arbitrary fields](complexity-theory/algebra-and-transforms/fourier-algorithms/fourier_depth/README.md) |
| 2026-12-14 20:51:03.6988243-08:00 | `complexity_results.zip` | [Study 08 · Bases and unrestricted batches of Fourier transforms](complexity-theory/algebra-and-transforms/fourier-algorithms/finite-group-transforms/README.md) · [Study 11 · How far matrix batch costs depart from additivity](complexity-theory/tensors/rank-and-data-movement/matrix-batches/README.md) · [Shared material](source-manifests/bundles/complexity_results/README.md) |
| 2026-12-15 10:35:23.0267892-08:00 | `nonabelian_harmonic_complexity.zip` | [Fourier transforms on nonabelian groups](complexity-theory/algebra-and-transforms/fourier-algorithms/nonabelian_harmonic_complexity/README.md) |
| 2026-12-15 11:28:46.5886799-08:00 | `fourier_extensions.zip` | [Bruhat FFTs and rank-one groups](complexity-theory/algebra-and-transforms/fourier-algorithms/fourier_extensions/README.md) |
| 2026-12-16 06:33:24.0646015-08:00 | `parabolic_lie_fft.zip` | [Parabolic transforms beyond rank one](complexity-theory/algebra-and-transforms/fourier-algorithms/parabolic_lie_fft/README.md) |

#### [Algorithms for ordinal arithmetic](complexity-theory/algebra-and-transforms/ordinal-arithmetic/README.md)

The ordinal paper covers output sizes, indexed access and matrix batches. Its task index is on page 2.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-12 15:16:47.7295697-08:00 | `cnf_complexity.zip` | [Complexity of Cantor normal form arithmetic](complexity-theory/algebra-and-transforms/ordinal-arithmetic/ordinal_arithmetic/README.md) |
| 2026-12-12 15:51:49.8643944-08:00 | `ordinal_acceleration.zip` | [Fast multiplication and ordinal powers](complexity-theory/algebra-and-transforms/ordinal-arithmetic/ordinal_arithmetic/README.md) |
| 2026-12-12 16:34:21.6141659-08:00 | `ordinal_arithmetic.zip` | [Complexity of ordinal arithmetic below ε₀](complexity-theory/algebra-and-transforms/ordinal-arithmetic/ordinal_arithmetic/README.md) |

#### [Quantum simulation and observables](complexity-theory/algebra-and-transforms/quantum-computation/README.md)

Distinguish the cost of one measurement, the size of a circuit at prescribed accuracy, the number of messages sent through a channel and the existence of a rational product state.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:31.4475257-08:00 | `matching_channel_research` | [Study 283 · Exact message cost of matching channels](complexity-theory/algebra-and-transforms/quantum-computation/matching_channel_research/README.md) |
| 2026-12-03 10:51:56.1287213-08:00 | `pauli_observable_complexity` | [Pauli observables and the commutation form](complexity-theory/algebra-and-transforms/quantum-computation/pauli_observable_complexity/README.md) |
| 2026-12-03 10:51:57.3937360-08:00 | `interaction_cycle_rank_simulation` | [Quantum simulation by interaction cycle rank](complexity-theory/algebra-and-transforms/quantum-computation/interaction_cycle_rank_simulation/README.md) |
| 2026-12-03 10:51:57.5293339-08:00 | `quantum_energy_density_2026-12-01` | [Quantum energy density from exact counting](complexity-theory/algebra-and-transforms/quantum-computation/quantum_energy_density_2026-12-01/README.md) |
| 2026-12-03 11:34:34.6187574-08:00 | `many_particle_complexity` | [Many-particle amplitudes in permutation symmetry sectors](complexity-theory/algebra-and-transforms/quantum-computation/many_particle_complexity/README.md) |

### [Matrix algorithms and functions](complexity-theory/matrices/README.md)

#### [Graph structure and matrix algorithms](complexity-theory/matrices/graph-matrices/README.md)

The tree-path algorithm is the starting point for the cycle-rank extension. The versioned triangle paper studies graph histories. For generic rigidity, see the permanent-based hitting set in study 39.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:55.7506613-08:00 | `deterministic_global_rigidity` | [Recognizing generic global rigidity](complexity-theory/matrices/graph-matrices/deterministic_global_rigidity/README.md) |
| 2026-12-03 10:51:57.6782474-08:00 | `clique_extension_research` | [Power laws for clique extension](complexity-theory/matrices/graph-matrices/clique_extension_research/README.md) |
| 2026-12-03 10:51:57.6902720-08:00 | `cycle_rank_path_statistics` | [Path matrix statistics beyond trees](complexity-theory/matrices/graph-matrices/cycle_rank_path_statistics/README.md) |
| 2026-12-03 10:51:57.8197937-08:00 | `four_cycle_research` | [Counting weighted four-cycles and edge sensitivity](complexity-theory/matrices/graph-matrices/four_cycle_research/README.md) |
| 2026-12-03 10:51:57.9328112-08:00 | `persistent_triangle_research` | [Cross-version sparse products and triangle traces](complexity-theory/matrices/graph-matrices/persistent_triangle_research/README.md) |
| 2026-12-03 10:51:58.0438342-08:00 | `tree_path_complexity` | [Batched path outer products on a tree](complexity-theory/matrices/graph-matrices/tree_path_complexity/README.md) |

#### [Rectangular products and graph speedups](complexity-theory/matrices/matrix-algorithms/README.md)

The papers on rectangular products give parallel applications, including different upper bounds for max-min products. Compare the output and preprocessing assumptions.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:57.8570052-08:00 | `matrix_speedups_extended` | [Bottleneck paths, equality and sparse Boolean products](complexity-theory/matrices/matrix-algorithms/matrix_speedups_extended/README.md) |
| 2026-12-03 10:51:57.9051284-08:00 | `online_matrix_latency_complexity` | [Latency limits for exact matrix queries](complexity-theory/matrices/matrix-algorithms/online_matrix_latency_complexity/README.md) |
| 2026-12-03 10:51:57.9963914-08:00 | `rectangular_mm_speedups` | [Rectangular products for shortest paths and witnesses](complexity-theory/matrices/matrix-algorithms/rectangular_mm_speedups/README.md) |
| 2026-12-03 10:51:58.0277726-08:00 | `sparse_dominance_lca_exponents_2026-12-02` | [Asymmetric sparse products, dominance and common ancestors](complexity-theory/matrices/matrix-algorithms/sparse_dominance_lca_exponents_2026-12-02/README.md) |
| 2026-12-03 10:51:58.0751838-08:00 | `weighted_threshold_research` | [Weighted threshold products and quantiles](complexity-theory/matrices/matrix-algorithms/weighted_threshold_research/README.md) |
| 2026-12-03 11:34:34.6292598-08:00 | `exact_rectangular_matrix_exponents` | [Study 108 · Dynamic inversion, determinants and reachability](complexity-theory/matrices/matrix-algorithms/dynamic_fault_tolerant_matrix_inverse_complexity/README.md) |
| 2026-12-16 10:06:57.5123452-08:00 | `dynamic_fault_tolerant_matrix_inverse_complexity.zip` | [Study 316 · Fault oracles, shortest paths and delayed determinants](complexity-theory/matrices/matrix-algorithms/dynamic_fault_tolerant_matrix_inverse_complexity/README.md) |

#### [Spectral invariants and matrix functions](complexity-theory/matrices/matrix-functions/README.md)

For affine defect, begin with the few-eigenvalue model, then read the extension to arbitrary spectra. For principal angles, compare frames and projectors before adding spare ambient dimension.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:55.9587330-08:00 | `affine_defect_matrix_functions` | [Affine defect for few known eigenvalues](complexity-theory/matrices/matrix-functions/affine_defect_matrix_functions/README.md) |
| 2026-12-03 10:51:56.0462223-08:00 | `barrier_curvature_research` | [Computing log-determinant barrier curvature](complexity-theory/matrices/matrix-functions/barrier_curvature_research/README.md) |
| 2026-12-03 10:51:56.0647321-08:00 | `cyclic_spectral_complexity_2026-12-03` | [Hiding global spectral invariants in a block cycle](complexity-theory/matrices/matrix-functions/cyclic_spectral_complexity_2026-12-03/README.md) |
| 2026-12-03 10:51:56.0805928-08:00 | `determinant_coefficient_complexity` | [A single coefficient of a determinant series](complexity-theory/matrices/matrix-functions/determinant_coefficient_complexity/README.md) |
| 2026-12-03 10:51:56.1020500-08:00 | `determinant_complexity_2026-12-02` | [Study 139 · Matrix and Fourier costs in determinant coefficients](complexity-theory/matrices/matrix-functions/determinant_coefficient_complexity/README.md) |
| 2026-12-03 10:51:56.1896580-08:00 | `principal_angle_complexity` | [Principal angles from frames versus projectors](complexity-theory/matrices/matrix-functions/principal_angle_complexity/README.md) |
| 2026-12-03 10:51:56.2075088-08:00 | `principal_angle_complexity_2026-12-03` | [Principal-angle statistics with spare ambient dimension](complexity-theory/matrices/matrix-functions/principal_angle_complexity_2026-12-03/README.md) |
| 2026-12-03 10:51:56.2415186-08:00 | `proveit_asymptotic_complexity_2026-12-01_2` | [Study 111 · Reporting every witness of a thin product](complexity-theory/matrices/matrix-algorithms/thin-product-witnesses/README.md) · [Study 138 · Low-rank Gaussian normalization versus full inversion](complexity-theory/matrices/matrix-functions/lowrank-gaussian/README.md) · [Shared material](source-manifests/bundles/proveit_asymptotic_complexity_2026-12-01_2/README.md) |
| 2026-12-03 10:51:56.4563379-08:00 | `remote_logdet_research` | [Remote coefficients of a log determinant](complexity-theory/matrices/matrix-functions/remote_logdet_research/README.md) |
| 2026-12-03 10:51:56.4890797-08:00 | `scalar_matrix_complexity_2026-12-01` | [Scalar statistics of banded matrices and Gram matrices](complexity-theory/matrices/matrix-functions/scalar_matrix_complexity_2026-12-01/README.md) |
| 2026-12-03 10:51:56.5642268-08:00 | `spectral_moment_hiding_2026-12-03` | [The first unknown spectral moment](complexity-theory/matrices/matrix-functions/spectral_moment_hiding_2026-12-03/README.md) |
| 2026-12-03 10:51:56.5818498-08:00 | `stationary_variance_complexity_2026-12-02` | [One variance under rank-one forcing](complexity-theory/matrices/matrix-functions/stationary_variance_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:56.5991689-08:00 | `trace_invariant_complexity` | [Classifying rational functions of matrix traces](complexity-theory/matrices/matrix-functions/trace_invariant_complexity/README.md) |
| 2026-12-03 10:51:58.9621911-08:00 | `asymptotic_complexity_research_2026-12-02_3` | [Study 133 · Drazin inverses after finite memory loss](complexity-theory/matrices/matrix-functions/finite-memory-inverses/README.md) · [Study 172 · Star tensors and polynomial comparison](complexity-theory/tensors/conversion/tensor-order/README.md) · [Shared material](source-manifests/bundles/asymptotic_complexity_research_2026-12-02_3/README.md) |
| 2026-12-03 11:34:34.6117548-08:00 | `affine_defect_arbitrary_spectra` | [Affine defect on arbitrary spectra](complexity-theory/matrices/matrix-functions/affine_defect_arbitrary_spectra/README.md) |
| 2026-12-03 11:34:34.6257580-08:00 | `sylvester_pole_rank` | [Pole rank and one Sylvester solution entry](complexity-theory/matrices/matrix-functions/sylvester_pole_rank/README.md) |
| 2026-12-16 09:25:19.8718902-08:00 | `division_free_parallel_determinant_complexity.zip` | [Study 315 · Parallel determinants and Pfaffians without division](complexity-theory/matrices/matrix-functions/division_free_parallel_determinant_complexity/README.md) |

#### [Product correction, chains and powering](complexity-theory/matrices/matrix-products/README.md)

Read low-rank verification before folded correction and the rank-residual paper. The last gives sharper bounds for integer inputs with cancellation.
The power-series study treats polynomial coefficients, composition and inversion. For fixed chains with a small final rank, use Study 121. The December 16 papers extend two other lines. Compare Studies 118 and 314 with 361 on attention, and 266 with 363 on polynomial matrices. Study 362 under algebra multiplication treats related order bases.

| Modified (Pacific) | Original source | Study and reading copies |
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
| 2026-12-16 08:28:19.6447707-08:00 | `power_series_polynomial_matrix_complexity.zip` | [Study 266 · Power-series composition and polynomial matrix circuits](complexity-theory/matrices/matrix-products/power_series_polynomial_matrix_complexity/README.md) |
| 2026-12-16 09:14:06.1270277-08:00 | `tied_attention.zip` | [Study 314 · A scalar output from tied attention layers](complexity-theory/matrices/matrix-products/attention-loss/README.md) |
| 2026-12-16 10:59:35.7350846-08:00 | `attention_learning_optimization_complexity.zip` | [Study 361 · Gated attention, ridge regression and conic optimization](complexity-theory/matrices/matrix-products/attention_learning_optimization_complexity/README.md) |
| 2026-12-16 13:48:58.0840190-08:00 | `polynomial_matrix_multivariate_sylvester_complexity.zip` | [Study 363 · Polynomial matrix bases, multivariate series and Sylvester systems](complexity-theory/matrices/matrix-products/polynomial_matrix_multivariate_sylvester_complexity/README.md) |
| 2026-12-17 12:58:11.4705110-08:00 | `frontier-complexity-patches.zip` | [Corrections and checks](complexity-theory/README.md#corrections-for-studies-361363) · [Study 361](complexity-theory/matrices/matrix-products/attention_learning_optimization_complexity/README.md) · [Study 362](complexity-theory/algebra-and-transforms/algebra-multiplication/ore_holonomic_pade_complexity/README.md) · [Study 363](complexity-theory/matrices/matrix-products/polynomial_matrix_multivariate_sylvester_complexity/README.md) |

#### [Sparse and structured linear algebra](complexity-theory/matrices/sparse-matrix-functions/README.md)

For bounded treewidth, begin with the Laplacian results and then the general inverse problem. The expander and planar results impose different restrictions.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:56.0079673-08:00 | `asymptotic_complexity_2026-12-02` | [Study 118 · One attention loss with variable labels](complexity-theory/matrices/matrix-products/attention-loss/README.md) · [Study 149 · Gaussian normalization on every bounded-degree expander](complexity-theory/matrices/sparse-matrix-functions/expander-gaussian-hardness/README.md) · [Shared material](source-manifests/bundles/asymptotic_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:56.1782232-08:00 | `planar_laplacian_complexity_2026-12-02` | [Shifted planar Laplacians and local covariance](complexity-theory/matrices/sparse-matrix-functions/planar_laplacian_complexity_2026-12-02/README.md) |
| 2026-12-03 10:51:56.5229553-08:00 | `sparse_gaussian_9_8` | [Gaussian determinants on degree-three graphs](complexity-theory/matrices/sparse-matrix-functions/sparse_gaussian_9_8/README.md) |
| 2026-12-03 10:51:56.5446640-08:00 | `spectral_complexity_2026-12-03` | [Thermal statistics on bounded-degree expanders](complexity-theory/matrices/sparse-matrix-functions/spectral_complexity_2026-12-03/README.md) |
| 2026-12-03 10:51:56.6253164-08:00 | `treewidth_inverse_research_2026-12-02` | [Full Laplacian inversion and all-pairs resistances](complexity-theory/matrices/sparse-matrix-functions/treewidth_inverse_research_2026-12-02/README.md) |
| 2026-12-03 10:51:56.6423939-08:00 | `treewidth_laplacian_research` | [Treewidth bounds for Laplacian statistics](complexity-theory/matrices/sparse-matrix-functions/treewidth_laplacian_research/README.md) |
| 2026-12-03 10:51:57.6547974-08:00 | `cauchy_displacement_research_2026-12-02` | [Scalar costs for Cauchy-like matrices](complexity-theory/matrices/sparse-matrix-functions/cauchy_displacement_research_2026-12-02/README.md) |
| 2026-12-03 10:51:57.6682482-08:00 | `cauchy_pseudoinverse_research_2026-12-03` | [Compressed Moore--Penrose inversion](complexity-theory/matrices/sparse-matrix-functions/cauchy_pseudoinverse_research_2026-12-03/README.md) |
| 2026-12-03 12:39:35.9359053-08:00 | `planar_spanning_tree_complexity` | [Weighted spanning trees through grid minors](complexity-theory/matrices/sparse-matrix-functions/planar_spanning_tree_complexity/README.md) |

### [Tensor rank and conversion](complexity-theory/tensors/README.md)

#### [Coarsening and tensor spectra](complexity-theory/tensors/coarsening/README.md)

Start with the spectral conversion gap for three groups. Two parallel hierarchy constructions then increase the number of retained groups. Universal sources and transport bounds address the limitations of these tests.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:59.0050255-08:00 | `coarsening_barrier` | [Transport bounds for switched matchings](complexity-theory/tensors/coarsening/coarsening_barrier/README.md) |
| 2026-12-03 10:51:59.0122145-08:00 | `coarsening_spectrum_research` | [Finite spectral tests and invisible antichains](complexity-theory/tensors/coarsening/coarsening_spectrum_research/README.md) |
| 2026-12-03 10:51:59.1750311-08:00 | `switched_wire_hierarchy` | [Exact levels of switched-wire coarsening](complexity-theory/tensors/coarsening/switched_wire_hierarchy/README.md) |
| 2026-12-03 10:51:59.1946179-08:00 | `tensor_coarsening_hierarchy_2026-12-01` | [Grouping tests with a growing number of parties](complexity-theory/tensors/coarsening/tensor_coarsening_hierarchy_2026-12-01/README.md) |
| 2026-12-03 10:51:59.2052207-08:00 | `tensor_dimension_hierarchies` | [Spectral dimension and grouping hierarchies](complexity-theory/tensors/coarsening/tensor_dimension_hierarchies/README.md) |
| 2026-12-03 10:51:59.2408095-08:00 | `tensor_order_universality` | [Boolean orders hidden by proper groupings](complexity-theory/tensors/coarsening/tensor_order_universality/README.md) |
| 2026-12-03 10:51:59.2497992-08:00 | `tensor_spectrum_conversion_gap` | [Noncrossing spectra and three-party groupings](complexity-theory/tensors/coarsening/tensor_spectrum_conversion_gap/README.md) |
| 2026-12-03 10:51:59.3062246-08:00 | `universal_tensor_sources` | [One source for every grouped perfect matching](complexity-theory/tensors/coarsening/universal_tensor_sources/README.md) |

#### [Tensor conversion rates and decision problems](complexity-theory/tensors/conversion/README.md)

The real-algebraic completeness paper answers the decision question in the star-tensor comparison paper. Compare planar conversion with the geometric rank bounds in the tensors topic.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:59.0252070-08:00 | `cubical_tensor_conversion` | [Conversion rates on Boolean cubes](complexity-theory/tensors/conversion/cubical_tensor_conversion/README.md) |
| 2026-12-03 10:51:59.1668308-08:00 | `sharp_tensor_simulation_research` | [Optimal overhead for simulating tensors by graphs](complexity-theory/tensors/conversion/sharp_tensor_simulation_research/README.md) |
| 2026-12-03 10:51:59.2292957-08:00 | `tensor_geometry_results_2026-12-01` | [Study 174 · Planar optima for cyclic tensor conversion](complexity-theory/tensors/conversion/cyclic-conversion/README.md) · [Study 180 · Grid routing and coarsening certificates](complexity-theory/tensors/coarsening/tensor_coarsening_hierarchy_2026-12-01/coarsening-checks/README.md) · [Shared material](source-manifests/bundles/tensor_geometry_results_2026-12-01/README.md) |
| 2026-12-03 10:51:59.2915823-08:00 | `tripartite_conversion` | [Conversion among tagged tripartite resources](complexity-theory/tensors/conversion/tripartite_conversion/README.md) |
| 2026-12-03 11:34:34.6572632-08:00 | `tensor_real_algebraic_completeness_2026-12-03` | [Real-algebraic completeness of star conversion](complexity-theory/tensors/conversion/tensor_real_algebraic_completeness_2026-12-03/README.md) |

#### [Graph tensors and shared resources](complexity-theory/tensors/graph-tensors/README.md)

Compare the graph coloring reduction with the subsequent result on permuting tensor legs. The hypergraph paper shares a package with the spectral-quantile study.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:59.0440174-08:00 | `graph_tensor_rigidity` | [Rigidity of the odd-cycle packing bound](complexity-theory/tensors/graph-tensors/graph_tensor_rigidity/README.md) |
| 2026-12-03 10:51:59.0722080-08:00 | `multipartite_tensor_rank_research` | [Complete multipartite graph tensor ranks](complexity-theory/tensors/graph-tensors/multipartite_tensor_rank_research/README.md) |
| 2026-12-03 10:51:59.0867985-08:00 | `permuted_tensor_rank_research_2026-12-03` | [Rank loss under permuting tensor legs](complexity-theory/tensors/graph-tensors/permuted_tensor_rank_research_2026-12-03/README.md) |
| 2026-12-03 10:51:59.1083874-08:00 | `proveit_boundary_and_capacity_2026-12-01` | [Study 70 · Displacement of a spectral quantile transition](combinatorics-and-probability/statistical-information/spectral-quantiles/README.md) · [Study 170 · Hypergraph shares and minimal spectral prices](complexity-theory/tensors/graph-tensors/hypergraph-shares/README.md) · [Shared material](source-manifests/bundles/proveit_boundary_and_capacity_2026-12-01/README.md) |
| 2026-12-03 10:51:59.1373774-08:00 | `proveit_graph_tensor_rank_hardness` | [Coloring gaps and graph tensor rank](complexity-theory/tensors/graph-tensors/proveit_graph_tensor_rank_hardness/README.md) |
| 2026-12-03 10:51:59.2820677-08:00 | `tree_tensor_activation` | [Activation and subrank on a common tree](complexity-theory/tensors/graph-tensors/tree_tensor_activation/README.md) |
| 2026-12-03 12:39:35.9830610-08:00 | `graph_tensor_amortization_research` | [Amortization across graph tensor libraries](complexity-theory/tensors/graph-tensors/graph_tensor_amortization_research/README.md) |

#### [Tensor network contraction](complexity-theory/tensors/networks/README.md)

The minor threshold and parity law concern fixed graphs. For varying edge dimensions read the articulation results followed by the theta-network case.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:57.0834666-08:00 | `anisotropic_theta_complexity` | [Variable bond dimensions on theta networks](complexity-theory/tensors/networks/anisotropic_theta_complexity/README.md) |
| 2026-12-03 10:51:57.4702076-08:00 | `proveit_complexity_dec02` | [Articulation laws for block tensor networks](complexity-theory/tensors/networks/proveit_complexity_dec02/README.md) |
| 2026-12-03 10:51:57.6065566-08:00 | `subcubic_tensor_complexity_2026-12-02` | [A minor threshold for tensor contraction](complexity-theory/tensors/networks/subcubic_tensor_complexity_2026-12-02/README.md) |

#### [Tensors, matrices and data movement](complexity-theory/tensors/rank-and-data-movement/README.md)

The circumradius argument leads to the planar three-cluster study. The heterogeneous batch paper is followed by the sharper leading constant in the game and batching paper. The bounded-dimension classification is closely related to study 15.

| Modified (Pacific) | Original source | Study and reading copies |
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

#### [Tensor crossings and partial-transpose rank](complexity-theory/tensors/tensor-crossings/README.md)

Begin with the simultaneous two-rank construction over arbitrary fields. For three wires, compare deleting a cut with assigning separate budgets to ordinary and transposed terms, then vary the wire dimensions. For equal wires in powers of two, read the cut-count theorem before the asymmetric Hadamard budget region.
Start with simultaneous crossings before comparing a specified set of admissible cuts with a freely chosen set. Check the field, wire dimensions and individual budget constraints.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:27.7845456-08:00 | `hadamard_rank_allocation` | [Study 287 · Hadamard cuts and asymmetric rank budgets](complexity-theory/tensors/tensor-crossings/hadamard_rank_allocation/README.md) |
| 2026-12-01 21:16:27.9066221-08:00 | `partial_transpose_rank` | [Study 288 · Partial transposes of the three-factor identity](complexity-theory/tensors/tensor-crossings/partial_transpose_rank/README.md) |
| 2026-12-01 21:16:27.9445691-08:00 | `restricted_crossing_research` | [Study 289 · The missing-cut penalty and fusion of restricted families](complexity-theory/tensors/tensor-crossings/restricted_crossing_research/README.md) |
| 2026-12-01 21:16:28.0434230-08:00 | `simultaneous_crossing_law_2026-11-30` | [Study 290 · Simultaneous crossing decompositions over all fields](complexity-theory/tensors/tensor-crossings/simultaneous_crossing_law_2026-11-30/README.md) |
| 2026-12-01 21:16:28.1820853-08:00 | `tensor_rank_allocation_2026-12-01` | [Study 291 · Rank allocation with two equal wire dimensions](complexity-theory/tensors/tensor-crossings/tensor_rank_allocation_2026-12-01/README.md) |
| 2026-12-01 21:16:28.2561426-08:00 | `uncrossing_few_cut_types` | [Study 292 · How many transversal cuts are necessary?](complexity-theory/tensors/tensor-crossings/uncrossing_few_cut_types/README.md) |

### [Exact and approximate counting](complexity-theory/counting/README.md)

#### [Graph algorithms and exact counting](complexity-theory/counting/graph-algorithms/README.md)

The connected-subset counter leads to the connectivity-gate and linear-hashing papers. For degree constraints compare forest counts with the Euler-tour reduction. Path matrices have a separate topic.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:57.1488129-08:00 | `bounded_arboricity_complexity` | [Deletion to bounded arboricity](complexity-theory/counting/graph-algorithms/bounded_arboricity_complexity/README.md) |
| 2026-12-03 10:51:57.1793052-08:00 | `connected_counting_research` | [Relative counting of connected vertex sets](complexity-theory/counting/graph-algorithms/connected_counting_research/README.md) |
| 2026-12-03 10:51:57.2050411-08:00 | `connectivity_complexity_breakthrough` | [Approximation with connectivity gates](complexity-theory/counting/graph-algorithms/connectivity_complexity_breakthrough/README.md) |
| 2026-12-03 10:51:57.2363360-08:00 | `degree_constrained_forests` | [Degree-constrained spanning forests](complexity-theory/counting/graph-algorithms/degree_constrained_forests/README.md) |
| 2026-12-03 10:51:57.3168167-08:00 | `euler_tour_cycle_rank` | [Euler tours by cycle rank](complexity-theory/counting/graph-algorithms/euler_tour_cycle_rank/README.md) |
| 2026-12-03 10:51:57.5403355-08:00 | `quota_factor_research` | [Approximate counting with degree quotas](complexity-theory/counting/graph-algorithms/quota_factor_research/README.md) |
| 2026-12-03 10:51:57.5661634-08:00 | `signed_multicover_research` | [Minimal domination and minimal multicovers](complexity-theory/counting/graph-algorithms/signed_multicover_research/README.md) |
| 2026-12-03 10:51:58.6726184-08:00 | `exact_connectivity_and_hidden_state_reconstruction_2026-12-02` | [Study 62 · Hidden linear systems at the optimal query horizon](complexity-theory/computation-and-information/query-complexity/compressed-matrix-queries/README.md) · [Study 195 · Exact connectivity profiles by independence number](complexity-theory/counting/graph-algorithms/component-profiles/README.md) · [Shared material](source-manifests/bundles/exact_connectivity_and_hidden_state_reconstruction_2026-12-02/README.md) |
| 2026-12-03 10:51:58.8862963-08:00 | `reliability_research` | [Reliability of cubic bipartite networks](complexity-theory/counting/graph-algorithms/reliability_research/README.md) |
| 2026-12-12 17:34:39.1075863-08:00 | `tour_spectra.zip` | [Distinct costs of Hamiltonian tours](complexity-theory/counting/graph-algorithms/tour_spectra/README.md) |
| 2026-12-12 17:59:47.3047676-08:00 | `long_paths.zip` | [Long paths, cycles and detours](complexity-theory/counting/graph-algorithms/long_paths/README.md) |
| 2026-12-12 18:37:39.6612390-08:00 | `feedback_sets.zip` | [Counting feedback vertex sets](complexity-theory/counting/graph-algorithms/feedback_sets/README.md) |
| 2026-12-13 15:31:42.8428301-08:00 | `dense_counts.zip` | [Exact counting for dense structured matrices](complexity-theory/counting/graph-algorithms/dense_counts/README.md) |
| 2026-12-13 16:56:31.2388641-08:00 | `pseudoforests.zip` | [Counting pseudoforests without multiplicity](complexity-theory/counting/graph-algorithms/pseudoforests/README.md) |
| 2026-12-14 11:38:15.0862003-08:00 | `bounded_degree_counts.zip` | [Counting vertex covers and bounded-degree deletions](complexity-theory/counting/graph-algorithms/bounded_degree_counts/README.md) |
| 2026-12-14 13:00:22.9612237-08:00 | `split_polar_counts.zip` | [Counting split graph deletions and colorings](complexity-theory/counting/graph-algorithms/split_polar_counts/README.md) |

#### [Integer constraints, flows and matroids](complexity-theory/counting/integer-counting/README.md)

Total-capacity counting is extended by the dense global constraints paper. For optimal submodular flows, read the full counter before the projection onto visible coordinates.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:57.2682145-08:00 | `dense_global_capacity` | [Dense constraints at sparse capacity cost](complexity-theory/counting/integer-counting/dense_global_capacity/README.md) |
| 2026-12-03 10:51:57.3015961-08:00 | `determinant_partition_research` | [Common bases and determinant partition sums](complexity-theory/counting/integer-counting/determinant_partition_research/README.md) |
| 2026-12-03 10:51:57.3337891-08:00 | `exact_delta_network` | [Exact budgets in projected delta-matroid networks](complexity-theory/counting/integer-counting/exact_delta_network/README.md) |
| 2026-12-03 10:51:57.4091236-08:00 | `mass_budget_counting` | [Counting by total row capacity](complexity-theory/counting/integer-counting/mass_budget_counting/README.md) |
| 2026-12-03 10:51:57.4252001-08:00 | `pfaffian_monoid_complexity` | [Global monoid constraints on Pfaffian networks](complexity-theory/counting/integer-counting/pfaffian_monoid_complexity/README.md) |
| 2026-12-03 10:51:57.4542000-08:00 | `projected_flow_complexity` | [Distinct visible restrictions of optimal flows](complexity-theory/counting/integer-counting/projected_flow_complexity/README.md) |
| 2026-12-03 10:51:57.6274268-08:00 | `submodular_flow_research` | [Approximate counting of optimal submodular flows](complexity-theory/counting/integer-counting/submodular_flow_research/README.md) |
| 2026-12-03 12:50:20.2968096-08:00 | `gibbs_flow_research` | [Gibbs weights on bounded integral flows](complexity-theory/counting/integer-counting/gibbs_flow_research/README.md) |

#### [Partition functions and interaction rank](complexity-theory/counting/partition-functions/README.md)

The adaptive-rank algorithm develops the low-rank pair-interaction method by choosing the contraction basis locally.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:57.0674091-08:00 | `adaptive_rank_research` | [Adaptive contraction by interaction rank](complexity-theory/counting/partition-functions/adaptive_rank_research/README.md) |
| 2026-12-03 10:51:57.1036786-08:00 | `block_holant_research` | [Histogram constraints and block cycle rank](complexity-theory/counting/partition-functions/block_holant_research/README.md) |
| 2026-12-03 10:51:57.4832011-08:00 | `quadratic_sparsification_research` | [Certified histograms for quadratic energies](complexity-theory/counting/partition-functions/quadratic_sparsification_research/README.md) |
| 2026-12-03 10:51:57.5516278-08:00 | `rank_interaction_counting` | [Low-rank pair interactions on large domains](complexity-theory/counting/partition-functions/rank_interaction_counting/README.md) |
| 2026-12-03 10:51:57.6168517-08:00 | `subexponential_exact_counting` | [Potts polynomials and spin-glass energy counts](complexity-theory/counting/partition-functions/subexponential_exact_counting/README.md) |

#### [Permanents and Hamiltonian sums](complexity-theory/counting/permanents/README.md)

Begin with sparse-plus-low-rank permanents, then Hamiltonian sums by sparse entries, feedback edges and individual blocks. Cycle profiles and path distributions give other outputs. For spectral estimates read the initial paper before the no-exceptions version.
For restricted input families, compare low-rank perturbations of symmetric circulants with prescribed spectra. The elliptic twist application encodes perfect matching counts as densities.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:57.0210513-08:00 | `ProveIt_Asymptotic_Complexity_2026-12-01` | [Study 156 · Bounded-dimension tensor transforms](complexity-theory/tensors/rank-and-data-movement/tensor-transform-classification/README.md) · [Study 203 · Length distributions for sparse-plus-low-rank paths](complexity-theory/counting/permanents/cycle-length-profiles/README.md) · [Shared material](source-manifests/bundles/ProveIt_Asymptotic_Complexity_2026-12-01/README.md) |
| 2026-12-03 10:51:57.1207517-08:00 | `block_local_hamiltonian_2026-12-02` | [Hamiltonian sums with block-local sparse corrections](complexity-theory/counting/permanents/block_local_hamiltonian_2026-12-02/README.md) |
| 2026-12-03 10:51:57.2230255-08:00 | `cycle_profile_research` | [Cycle profiles of sparse-plus-low-rank matrices](complexity-theory/counting/permanents/cycle_profile_research/README.md) |
| 2026-12-03 10:51:57.3614240-08:00 | `hamiltonian_feedback_rank_2026-12-01` | [Hamiltonian sums by feedback edges](complexity-theory/counting/permanents/hamiltonian_feedback_rank_2026-12-01/README.md) |
| 2026-12-03 10:51:57.5761673-08:00 | `sparse_lowrank_exact_research` | [Sparse-plus-low-rank permanents and hafnians](complexity-theory/counting/permanents/sparse_lowrank_exact_research/README.md) |
| 2026-12-03 10:51:57.5889159-08:00 | `sparse_lowrank_hamiltonian` | [Hamiltonian sums by sparse entry count](complexity-theory/counting/permanents/sparse_lowrank_hamiltonian/README.md) |
| 2026-12-03 10:51:58.8224310-08:00 | `near_identity_permanent` | [Permanent hardness close to identity](complexity-theory/counting/permanents/near_identity_permanent/README.md) |
| 2026-12-03 10:51:58.9159741-08:00 | `spectral_permanent_no_exceptions_2026-12-01` | [Every balanced two-point spectrum](complexity-theory/counting/permanents/spectral_permanent_no_exceptions_2026-12-01/README.md) |
| 2026-12-03 10:51:58.9239708-08:00 | `spectral_permanent_research` | [Local hardness on fixed spectral orbits](complexity-theory/counting/permanents/spectral_permanent_research/README.md) |
| 2026-12-03 13:34:09.8449531-08:00 | `balanced_hamiltonian_permanents` | [Hamiltonian cycles in balanced positive matrices](complexity-theory/counting/permanents/balanced_hamiltonian_permanents/README.md) |

#### [Projected counting and sampling](complexity-theory/counting/projected-counting/README.md)

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:57.4421997-08:00 | `projected_constraint_counting` | [Prime-power projectors for local constraints](complexity-theory/counting/projected-counting/projected_constraint_counting/README.md) |
| 2026-12-12 17:58:47.0696725-08:00 | `perfect_projection.zip` | [Uniform sampling from projected solutions](complexity-theory/counting/projected-counting/perfect_projection/README.md) |
| 2026-12-13 16:18:04.4058932-08:00 | `fiber_spectra.zip` | [Projected counting through multiplicity spectra](complexity-theory/counting/projected-counting/fiber_spectra/README.md) |
| 2026-12-13 16:19:10.0544227-08:00 | `spectral_counting.zip` | [Counting circuit images and quantum supports](complexity-theory/counting/projected-counting/fiber_spectra/README.md) |

#### [SAT, Max-SAT and circuit counting](complexity-theory/counting/sat/README.md)

Use biconnected incidence blocks for CNF. The finite-state compiler also accepts constraints specified by transition rules.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-13 14:55:23.2312176-08:00 | `sparse_outputs.zip` | [Hitting Set and sparse Max-SAT outputs](complexity-theory/counting/sat/sparse_outputs/README.md) |
| 2026-12-13 16:16:43.9196348-08:00 | `layer_count.zip` | [Counting solutions of shallow circuits](complexity-theory/counting/sat/layer_count/README.md) |
| 2026-12-14 16:55:55.0255377-08:00 | `sat_cyclic_core_2026-12-14.zip` | [SAT counting by cyclic core compression](complexity-theory/counting/sat/subexponential_sat/README.md) |
| 2026-12-14 16:56:46.2685601-08:00 | `subexponential_sat_progress.zip` | [Compilation of finite-state constraints](complexity-theory/counting/sat/subexponential_sat_progress/README.md) |
| 2026-12-14 16:57:28.1078735-08:00 | `subexponential_sat_cycles.zip` | [Cycle surplus and digit lifting in SAT](complexity-theory/counting/sat/subexponential_sat/README.md) |
| 2026-12-14 17:01:13.8066425-08:00 | `subexponential_sat.zip` | [Subexponential SAT with local parity tests](complexity-theory/counting/sat/subexponential_sat/README.md) |

### [Subexponential SAT and exact contraction](complexity-theory/subexponential-sat/README.md)

These 42 folders were modified in October and filed in the fifth December 16 delivery. Study 318 is an independent manuscript. The other 41 refine the Boolean-network approach in successive groups of 7, 8, 5, 9, 5 and 7. Read the [comparison with Study 18](complexity-theory/subexponential-sat/README.md) for the later bounds. The [source manifest](source-manifests/archives-2026-12-16-05.tsv) gives the individual member times and hashes.

#### [SAT algorithms, density and exponent barriers](complexity-theory/subexponential-sat/sat-algorithms/README.md)

Use the independent integer-clique algorithm for a bound in variables or clauses. For density-sensitive exact counting, compare the two parity constructions. The conditional compression study identifies what a faster general algorithm would require.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-10-26 17:40:32.5136358-07:00 | `sat_density_improvement` | [Study 319 · Density-sensitive exact counting for fixed-width CNF](complexity-theory/subexponential-sat/sat-algorithms/sat_density_improvement/README.md) · [Joint paper with 325](complexity-theory/subexponential-sat/sat-algorithms/eth_density_refinement/report.pdf) |
| 2026-10-26 17:46:53.9659393-07:00 | `claude-2o-n-3sat` | [Study 318 · Subexponential exact counting by integer cliques](complexity-theory/subexponential-sat/sat-algorithms/claude-2o-n-3sat/README.md) · [Reading PDF](complexity-theory/subexponential-sat/sat-algorithms/claude-2o-n-3sat/eth.pdf) · [Reconstructed TeX](complexity-theory/subexponential-sat/sat-algorithms/claude-2o-n-3sat/eth_reconstructed.tex) |
| 2026-10-26 17:52:24.3837965-07:00 | `3sat_asymptotic_analysis` | [Study 320 · Limits of mode enumeration and conditional compression](complexity-theory/subexponential-sat/sat-algorithms/3sat_asymptotic_analysis/README.md) |
| 2026-10-26 17:57:42.9984251-07:00 | `eth_density_refinement` | [Study 325 · Sparse parity checks and additive Max-SAT approximation](complexity-theory/subexponential-sat/sat-algorithms/eth_density_refinement/README.md) |

#### [Recovery precision and collision packing](complexity-theory/subexponential-sat/precision-and-packing/README.md)

For reconstruction loss start with Hermite precision. For the number of packets, compare deterministic balancing of rows, moments and matchings. These estimates feed later recursive schedules.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-10-26 17:52:26.2504928-07:00 | `3sat_precision_refinement` | [Study 321 · Exact Hermite precision and an optimal taper](complexity-theory/subexponential-sat/precision-and-packing/3sat_precision_refinement/README.md) |
| 2026-10-26 17:57:42.9810617-07:00 | `3sat_refinement` | [Study 322 · A sharp incidence-degree cap for the parity lift](complexity-theory/subexponential-sat/precision-and-packing/3sat_refinement/README.md) |
| 2026-10-26 17:57:42.9974059-07:00 | `eth_contraction_improvements` | [Study 324 · Tapered contraction and streamed coefficient extraction](complexity-theory/subexponential-sat/precision-and-packing/eth_contraction_improvements/README.md) |
| 2026-10-26 18:57:15.2551437-07:00 | `3sat_round2_refinement` | [Study 326 · Matching potentials and a two-stage contraction schedule](complexity-theory/subexponential-sat/precision-and-packing/3sat_round2_refinement/README.md) |
| 2026-10-26 18:57:15.4563667-07:00 | `eth_asymmetric_packet_balancing` | [Study 327 · Asymmetric child degrees and annular Cauchy modes](complexity-theory/subexponential-sat/precision-and-packing/eth_asymmetric_packet_balancing/README.md) |
| 2026-10-26 18:57:15.5482869-07:00 | `eth_balanced_packing` | [Study 328 · Two-stage balancing of packet loads](complexity-theory/subexponential-sat/precision-and-packing/eth_balanced_packing/README.md) |
| 2026-10-26 18:57:15.6241001-07:00 | `eth_high_moment` | [Study 329 · Higher moments and nearly lossless packet padding](complexity-theory/subexponential-sat/precision-and-packing/eth_high_moment/README.md) · [Joint paper with 328](complexity-theory/subexponential-sat/precision-and-packing/eth_balanced_packing/report.pdf) |
| 2026-10-26 18:57:15.8658214-07:00 | `eth_packet_refinement` | [Study 331 · Deterministic pair loads and additive precision reserves](complexity-theory/subexponential-sat/precision-and-packing/eth_packet_refinement/README.md) · [Joint paper with 328](complexity-theory/subexponential-sat/precision-and-packing/eth_balanced_packing/report.pdf) |
| 2026-10-26 19:02:04.1067058-07:00 | `eth_matching_refinement` | [Study 333 · Near-perfect packet packing via matchings](complexity-theory/subexponential-sat/precision-and-packing/eth_matching_refinement/README.md) · [Joint paper with 328](complexity-theory/subexponential-sat/precision-and-packing/eth_balanced_packing/report.pdf) |

#### [Cauchy modes and exact kernel algorithms](complexity-theory/subexponential-sat/cauchy-kernels/README.md)

Compare the two-adic weight of a Cauchy mode with the arithmetic cost of producing its feature table. The full-block construction changes the mode slope. Later papers accelerate the exact local calculations.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-10-26 17:57:42.9914134-07:00 | `cauchy_mode_improvement` | [Study 323 · Factorial Cauchy modes for exact contraction](complexity-theory/subexponential-sat/cauchy-kernels/cauchy_mode_improvement/README.md) |
| 2026-10-26 18:57:15.7490686-07:00 | `eth_joint_cauchy` | [Study 330 · Full crossing blocks and integral Cauchy modes](complexity-theory/subexponential-sat/cauchy-kernels/eth_joint_cauchy/README.md) |
| 2026-10-26 18:57:15.9635186-07:00 | `eth_recursive_refinement` | [Study 332 · A missing residue class in the Cauchy kernel](complexity-theory/subexponential-sat/cauchy-kernels/eth_recursive_refinement/README.md) |
| 2026-10-26 19:30:59.6265764-07:00 | `subexponential_sat_kernel_improvements` | [Study 335 · Smith valuations and projective coefficient filters](complexity-theory/subexponential-sat/cauchy-kernels/subexponential_sat_kernel_improvements/README.md) |
| 2026-10-26 19:34:06.6723103-07:00 | `sat_frontier_improvements` | [Study 338 · Variable arities and quadratic Cauchy feature tables](complexity-theory/subexponential-sat/cauchy-kernels/sat_frontier_improvements/README.md) |
| 2026-10-26 20:13:04.4345927-07:00 | `eth_adaptive_exact_kernels` | [Study 341 · Streamed conditioning and fused Cauchy transitions](complexity-theory/subexponential-sat/cauchy-kernels/eth_adaptive_exact_kernels/README.md) |
| 2026-10-26 20:53:42.6057886-07:00 | `sat_affine_cauchy` | [Study 348 · Affine and cyclic plans with fast Cauchy transforms](complexity-theory/subexponential-sat/cauchy-kernels/sat_affine_cauchy/README.md) |

#### [Adaptive schedules and contraction trees](complexity-theory/subexponential-sat/adaptive-contraction/README.md)

Start with the separate costs of streamed evaluation and cached tables. The choice of groups, separators or trees can depend on the observed mode weights. Look for charges for child tables as well as final products.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-10-26 19:30:59.3685814-07:00 | `subexponential_sat_frontier` | [Study 334 · Multistage schedules, cached scores and residual precision](complexity-theory/subexponential-sat/adaptive-contraction/subexponential_sat_frontier/README.md) |
| 2026-10-26 19:30:59.9080257-07:00 | `subsat_contraction_tree` | [Study 336 · Cached contraction trees and linear Cauchy prefixes](complexity-theory/subexponential-sat/adaptive-contraction/subsat_contraction_tree/README.md) |
| 2026-10-26 19:34:06.6074359-07:00 | `sat_adaptive_contraction` | [Study 337 · Adaptive triples and streamed separator summation](complexity-theory/subexponential-sat/adaptive-contraction/sat_adaptive_contraction/README.md) |
| 2026-10-26 20:13:01.9280535-07:00 | `3sat_round3_frontier` | [Study 339 · Variable grouping alphabets and centered packet extraction](complexity-theory/subexponential-sat/adaptive-contraction/3sat_round3_frontier/README.md) |
| 2026-10-26 20:13:02.0680239-07:00 | `eth_adaptive_schedules` | [Study 340 · Rational schedules and incremental matching potentials](complexity-theory/subexponential-sat/adaptive-contraction/eth_adaptive_schedules/README.md) |
| 2026-10-26 20:13:06.8114801-07:00 | `sat_adaptive_bounds` | [Study 342 · Linear flags and adaptive matrix contraction](complexity-theory/subexponential-sat/adaptive-contraction/sat_adaptive_bounds/README.md) |
| 2026-10-26 20:13:07.9093869-07:00 | `sat_adaptive_frontier` | [Study 343 · Adaptive quartets, joint covariance and degree flow](complexity-theory/subexponential-sat/adaptive-contraction/sat_adaptive_frontier/README.md) |
| 2026-10-26 20:13:09.3986494-07:00 | `sat_adaptive_matrix_partition` | [Study 344 · Nine-group triangles and streamed separators](complexity-theory/subexponential-sat/adaptive-contraction/sat_adaptive_matrix_partition/README.md) · [Joint paper with 342](complexity-theory/subexponential-sat/adaptive-contraction/sat_adaptive_bounds/report/report.pdf) |
| 2026-10-26 20:13:10.5385584-07:00 | `sat_adaptive_tree_certificate` | [Study 345 · Adaptive tree averaging and exact full-table width](complexity-theory/subexponential-sat/adaptive-contraction/sat_adaptive_tree_certificate/README.md) |
| 2026-10-26 20:13:12.9454114-07:00 | `subexponential_sat_adaptive_four` | [Study 346 · Sharp four-block contractions and adaptive separators](complexity-theory/subexponential-sat/adaptive-contraction/subexponential_sat_adaptive_four/README.md) |

#### [Affine geometry and support certificates](complexity-theory/subexponential-sat/affine-plans/README.md)

Use finite affine planes to give several contraction plans for the same instance. A support certificate bounds the cost of the selected operations. Joint choices can lower storage and improve on separate pairwise estimates.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-10-26 20:53:43.1554091-07:00 | `sat_affine_contraction` | [Study 349 · Joint time and storage selection on the affine plane](complexity-theory/subexponential-sat/affine-plans/sat_affine_contraction/README.md) |
| 2026-10-26 20:53:45.1333597-07:00 | `sat_affine_plane` | [Study 350 · Sharp four-plan averaging on nine affine points](complexity-theory/subexponential-sat/affine-plans/sat_affine_plane/README.md) · [Joint paper with 349](complexity-theory/subexponential-sat/affine-plans/sat_affine_contraction/report.pdf) |
| 2026-10-26 20:53:45.7029266-07:00 | `sat_pairwise_certificates` | [Study 351 · Weighted pair certificates and low-degree streaming](complexity-theory/subexponential-sat/affine-plans/sat_pairwise_certificates/README.md) |
| 2026-10-26 20:54:04.5565354-07:00 | `sat_affine_geometry` | [Study 352 · Punctured affine menus and Toeplitz packet actions](complexity-theory/subexponential-sat/affine-plans/sat_affine_geometry/README.md) |
| 2026-10-27 08:38:31.5744785-07:00 | `sat_compatible_affine` | [Study 353 · Twelve compatible plans from a ten-point extension](complexity-theory/subexponential-sat/affine-plans/sat_compatible_affine/README.md) |
| 2026-10-27 08:38:32.7943702-07:00 | `3sat_partial_affine` | [Study 355 · Partial affine duplication for literal-occurrence bounds](complexity-theory/subexponential-sat/affine-plans/3sat_partial_affine/README.md) |

#### [Rectangular products and degree-sensitive contraction](complexity-theory/subexponential-sat/rectangular-contraction/README.md)

Compare the matrix bounds used for each contraction tree, the degree promised at the root and the cost of arithmetic in the required ring. For an estimate per literal occurrence use the equality-tree construction.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-10-26 20:13:14.1223091-07:00 | `subsat_rectangular` | [Study 347 · Rectangular tables and optimal independent-jet precision](complexity-theory/subexponential-sat/rectangular-contraction/subsat_rectangular/README.md) |
| 2026-10-27 08:38:32.2148022-07:00 | `3sat_consistency` | [Study 354 · Support consistency and degree-sensitive recursion](complexity-theory/subexponential-sat/rectangular-contraction/3sat_consistency/README.md) · [Joint paper with 359](complexity-theory/subexponential-sat/rectangular-contraction/sat_rectangular_refinement/report.pdf) |
| 2026-10-27 08:38:33.3834233-07:00 | `3sat_rectangular_research` | [Study 356 · Exact rectangular products and a sparse equality encoding](complexity-theory/subexponential-sat/rectangular-contraction/3sat_rectangular_research/README.md) |
| 2026-10-27 08:38:35.9473552-07:00 | `eth_rectangular_portfolios` | [Study 357 · Rectangular portfolios and separable matching potentials](complexity-theory/subexponential-sat/rectangular-contraction/eth_rectangular_portfolios/README.md) |
| 2026-10-27 08:38:36.7941728-07:00 | `sat_minimax` | [Study 358 · Minimax contraction via support convex hulls](complexity-theory/subexponential-sat/rectangular-contraction/sat_minimax/README.md) |
| 2026-10-27 08:38:37.3226681-07:00 | `sat_rectangular_refinement` | [Study 359 · Weighted triples and characteristic-zero rectangular products](complexity-theory/subexponential-sat/rectangular-contraction/sat_rectangular_refinement/README.md) |

### [Hardness and exact inference](complexity-theory/hardness-and-inference/README.md)

#### [Expected determinants and independence](complexity-theory/hardness-and-inference/expected-determinants/README.md)

Start with rank-two updates. Coupling and precision give different hardness regimes. For correlated variables, compare the limited-independence construction with the maximal-independence threshold.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:58.6162199-08:00 | `annealed_determinant_precision_2026-12-02` | [A precision hierarchy for weak random determinants](complexity-theory/hardness-and-inference/expected-determinants/annealed_determinant_precision_2026-12-02/README.md) |
| 2026-12-03 10:51:58.6252238-08:00 | `annealed_determinant_spectral_law` | [Weak noncommuting determinant updates](complexity-theory/hardness-and-inference/expected-determinants/annealed_determinant_spectral_law/README.md) |
| 2026-12-03 10:51:58.6929884-08:00 | `fixed_coupling_determinants_2026-12-02` | [Fixed-coupling hardness through long paths](complexity-theory/hardness-and-inference/expected-determinants/fixed_coupling_determinants_2026-12-02/README.md) |
| 2026-12-03 10:51:58.7457116-08:00 | `limited_independence_determinants` | [Limited independence and rank-one updates](complexity-theory/hardness-and-inference/expected-determinants/limited_independence_determinants/README.md) |
| 2026-12-03 10:51:58.8129868-08:00 | `maximal_independence_determinant_2026-12-02` | [Maximal incomplete independence for determinants](complexity-theory/hardness-and-inference/expected-determinants/maximal_independence_determinant_2026-12-02/README.md) |
| 2026-12-03 10:51:58.8758784-08:00 | `rank_two_annealed_determinant` | [A rank-two threshold for expected determinants](complexity-theory/hardness-and-inference/expected-determinants/rank_two_annealed_determinant/README.md) |

#### [Gaussian, optical and local inference](complexity-theory/hardness-and-inference/inference-hardness/README.md)

Compare the observable, precision model and hardness premise before transferring a bound between optical amplitudes, sign correlations, volume and moment computations.

The nearest-zero paper gives a complexity barrier on flat tori of varying dimension. The symplectic observation paper compares efficient tests after different forms of linear compression.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:33.1747084-08:00 | `schur_photon_complexity` | [Study 297 · Entanglement depth and the cost of a photon coincidence](complexity-theory/hardness-and-inference/inference-hardness/schur_photon_complexity/README.md) |
| 2026-12-01 21:16:33.2227910-08:00 | `three_layers_and_unit_circle` | [Study 298 · The support of depth-three linear optics](complexity-theory/hardness-and-inference/inference-hardness/three-layer-optics/README.md) · [Simultaneous generators on the rational unit circle](number-theory/number-fields/primitive-roots/unit-circle-generators/README.md) · [Shared material](source-manifests/bundles/three_layers_and_unit_circle/README.md) |
| 2026-12-02 17:24:36.6942511-08:00 | `gaussian_parity_research_2026-12-02` | [Study 300 · Extremal Gaussian sign parity and permanent hardness](complexity-theory/hardness-and-inference/inference-hardness/gaussian_parity_research_2026-12-02/README.md) |
| 2026-12-03 10:51:58.6453441-08:00 | `complexity_transfers_2026-12-02` | [Study 189 · Linear hashing and relative counting](complexity-theory/counting/graph-algorithms/connectivity_complexity_breakthrough/hashing-checks/README.md) · [Study 233 · Inverse assignment inference near uniformity](complexity-theory/hardness-and-inference/inference-hardness/inverse-assignment/README.md) · [Shared material](source-manifests/bundles/complexity_transfers_2026-12-02/README.md) |
| 2026-12-03 10:51:58.7005612-08:00 | `gaussian_inference_research` | [Exact inference near a Gaussian density](complexity-theory/hardness-and-inference/inference-hardness/gaussian_inference_research/README.md) |
| 2026-12-03 10:51:58.7094989-08:00 | `gaussian_orthant_complexity` | [A single Gaussian orthant](complexity-theory/hardness-and-inference/inference-hardness/gaussian_orthant_complexity/README.md) |
| 2026-12-03 10:51:58.7234999-08:00 | `gaussian_random_observations_complexity` | [Gaussian leaf variance after random observations](complexity-theory/hardness-and-inference/inference-hardness/gaussian_random_observations_complexity/README.md) |
| 2026-12-03 10:51:58.7557912-08:00 | `local_inference_hardness_2026-11-30` | [One assignment marginal near uniformity](complexity-theory/hardness-and-inference/inference-hardness/local_inference_hardness_2026-11-30/README.md) |
| 2026-12-03 10:51:58.7757846-08:00 | `local_probabilities_and_rational_rank` | [Study 238 · Local optical transition probabilities](complexity-theory/hardness-and-inference/inference-hardness/local-optical-probabilities/README.md) · [Study 263 · Rational orthogonal dimension with local realizations](complexity-theory/games-and-optimization/optimization/rational-orthogonal-rank/README.md) · [Shared material](source-manifests/bundles/local_probabilities_and_rational_rank/README.md) |
| 2026-12-03 10:51:58.8480468-08:00 | `proveit_three_player_games_and_gaussian_moments_2026-12-01` | [Study 237 · Gaussian moment matching with hard normalization](complexity-theory/hardness-and-inference/inference-hardness/gaussian-moment-hierarchy/README.md) · [Study 255 · Affine encoding by paired actions](complexity-theory/games-and-optimization/games/three_player_equilibrium/affine-game-checks/README.md) · [Shared material](source-manifests/bundles/proveit_three_player_games_and_gaussian_moments_2026-12-01/README.md) |

#### [Matching and spanning tree hardness](complexity-theory/hardness-and-inference/matching-hardness/README.md)

The two stochastic matching papers treat dense and sparse hosts in parallel. The download suffix gives no scientific ordering.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:58.6324735-08:00 | `checkerboard-permanent` | [The permanent on one checkerboard color](complexity-theory/hardness-and-inference/matching-hardness/checkerboard-permanent/README.md) |
| 2026-12-03 10:51:58.6594051-08:00 | `cubic_matching_research` | [Perfect matchings in cubic graphs of large girth](complexity-theory/hardness-and-inference/matching-hardness/cubic_matching_research/README.md) |
| 2026-12-03 10:51:58.9394738-08:00 | `stochastic_matching_research` | [Rare deficiencies in dense stochastic matching](complexity-theory/hardness-and-inference/matching-hardness/stochastic_matching_research/README.md) |
| 2026-12-03 10:51:58.9477312-08:00 | `stochastic_matching_research_2` | [Stochastic matching on nearly acyclic hosts](complexity-theory/hardness-and-inference/matching-hardness/stochastic_matching_research_2/README.md) |
| 2026-12-03 12:50:20.4324291-08:00 | `spanning_tree_overlap_research_2026-12-03` | [Overlap of two random spanning trees](complexity-theory/hardness-and-inference/matching-hardness/spanning_tree_overlap_research_2026-12-03/README.md) |

#### [Spin systems and local observables](complexity-theory/hardness-and-inference/spin-models/README.md)

| Modified (Pacific) | Original source | Study and reading copies |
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

Read the four-player rational team construction first. The paired-multiplier and elliptic-curve arguments give distinct three-player proofs. The welfare threshold uses both. A companion to the Gaussian moment paper treats symmetric equilibria.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:58.1680365-08:00 | `asymptotic_complexity_2026-12-02_2` | [Study 252 · Certified concurrent mean-payoff games](complexity-theory/games-and-optimization/games/mean-payoff-certificates/README.md) · [Study 11 · How far matrix batch costs depart from additivity](complexity-theory/tensors/rank-and-data-movement/matrix-batches/batch-certificates/README.md) · [Shared material](source-manifests/bundles/asymptotic_complexity_2026-12-02_2/README.md) |
| 2026-12-03 10:51:58.2538832-08:00 | `exact_parametric_stochastic_games` | [Polynomial delay for parametric stochastic games](complexity-theory/games-and-optimization/games/exact_parametric_stochastic_games/README.md) |
| 2026-12-03 10:51:58.3124028-08:00 | `rational_optimal_policy_threshold` | [Rational optimal policies at short horizons](complexity-theory/games-and-optimization/games/rational_optimal_policy_threshold/README.md) |
| 2026-12-03 10:51:58.3294554-08:00 | `rational_team_games` | [Rational symmetric equilibrium in four-player teams](complexity-theory/games-and-optimization/games/rational_team_games/README.md) |
| 2026-12-03 10:51:58.3727080-08:00 | `three_player_equilibrium` | [Three-player equilibrium via paired multipliers](complexity-theory/games-and-optimization/games/three_player_equilibrium/README.md) |
| 2026-12-03 10:51:58.3867087-08:00 | `three_player_team_games` | [Three-player equilibrium via an elliptic curve](complexity-theory/games-and-optimization/games/three_player_team_games/README.md) |
| 2026-12-03 10:51:58.4020808-08:00 | `welfare_optimization_threshold` | [Rational welfare optimization in team games](complexity-theory/games-and-optimization/games/welfare_optimization_threshold/README.md) |

#### [Integer, convex and semidefinite optimization](complexity-theory/games-and-optimization/optimization/README.md)

The local search and semidefinite papers address different models. For matrix games and stochastic policies use the games guide.
Compare the limits of finite semidefinite representability with quantitative lower bounds for approximating sets close to the Euclidean ball.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:29.2124911-08:00 | `nearly_euclidean_hyperbolicity` | [Study 302 · Hyperbolicity cones near the ball without finite semidefinite lifts](complexity-theory/games-and-optimization/optimization/nearly_euclidean_hyperbolicity/README.md) |
| 2026-12-02 17:38:31.8162403-08:00 | `near_ball_sdp` | [Study 303 · Robust semidefinite lower bounds near the Euclidean ball](complexity-theory/games-and-optimization/optimization/near_ball_sdp/README.md) |
| 2026-12-03 10:51:58.0993199-08:00 | `ai_math_research` | [Study 78 · List recovery of integral lattice isometries](complexity-theory/algebra-and-transforms/computational-number-theory/lattice-isometry-lists/README.md) · [Study 260 · Graver norms and normalized determinants](complexity-theory/games-and-optimization/optimization/determinant-bounds/README.md) · [Shared material](source-manifests/bundles/ai_math_research/README.md) |
| 2026-12-03 10:51:58.2114743-08:00 | `asymptotic_complexity_barriers_2026-12-02` | [Study 96 · Counting hardness of group-algebra rank](complexity-theory/algebra-and-transforms/algebra-multiplication/group-algebra-rank/README.md) · [Study 257 · Convex mixing in local face search](complexity-theory/games-and-optimization/optimization/convex-mixing/README.md) · [Shared material](source-manifests/bundles/asymptotic_complexity_barriers_2026-12-02/README.md) |
| 2026-12-03 10:51:58.2416527-08:00 | `elliptope_rank_gap_2026-12-02` | [Rational correlation matrices of rank two or three](complexity-theory/games-and-optimization/optimization/elliptope_rank_gap_2026-12-02/README.md) |
| 2026-12-03 10:51:58.2658899-08:00 | `geometric_sdp_lower_bounds` | [Common semidefinite relaxations for matching and tours](complexity-theory/games-and-optimization/optimization/geometric_sdp_lower_bounds/README.md) |
| 2026-12-03 10:51:58.3390440-08:00 | `regular_graph_sdp_threshold` | [Cut-parity thresholds for regular graphs](complexity-theory/games-and-optimization/optimization/regular_graph_sdp_threshold/README.md) |
| 2026-12-03 10:51:58.3631877-08:00 | `subquadratic_determinant_ilp_2026-12-01` | [Min-plus convolution for integer programs](complexity-theory/games-and-optimization/optimization/subquadratic_determinant_ilp_2026-12-01/README.md) |

## [Persistent sequences](persistent-sequences/README.md)

TideSeq describes itself as a follow-up to SliceJoin and includes its code for comparison. RankSort studies sorting a slice.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-12 17:31:56.8728601-08:00 | `ranksort.zip` | [Persistent sorting and range statistics](persistent-sequences/ranksort/README.md) |
| 2026-12-12 18:05:17.4127487-08:00 | `slicejoin.zip` | [SliceJoin and constant-time sequence cuts](persistent-sequences/slicejoin/README.md) |
| 2026-12-12 18:36:41.8680249-08:00 | `tideseq.zip` | [TideSeq and persistent sequence updates](persistent-sequences/tideseq/README.md) |

## [Unknot recognition](unknot-recognition/README.md)

The open-resolution paper cites the December 2 diagram compiler. The short-products paper then cites the open-resolution paper. The balanced-block paper develops a separate argument from ProveIt Report 39.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-02 09:49:06.1961201-08:00 | `unknot_balanced_blocks.zip` | [Balanced underpass blocks for unknot recognition](unknot-recognition/unknot_balanced_blocks/README.md) |
| 2026-12-02 09:50:15.9157024-08:00 | `unknot_detection_2026-12-02.zip` | [Compiling knot diagrams into real equations](unknot-recognition/unknot_detection/README.md) |
| 2026-12-12 17:37:52.0643987-08:00 | `unknot_trees.zip` | [Unknot recognition by counting open resolutions](unknot-recognition/unknot_trees/README.md) |
| 2026-12-12 18:18:14.2177294-08:00 | `unknot_width.zip` | [Short products and unknot recognition](unknot-recognition/unknot_width/README.md) |

## [Number theory](number-theory/README.md)

### [Analytic number theory and L-functions](number-theory/analytic/README.md)

#### [Consequences of Dirichlet GRH](number-theory/analytic/dirichlet-grh/README.md)

Start with the shorter selection of results. The full article marks assumptions and distinguishes reductions to open estimates.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.6401069-08:00 | `Article` | [Beyond the Riemann hypothesis for Dirichlet L-functions](number-theory/analytic/dirichlet-grh/beyond-dirichlet-grh/README.md) |

#### [Detecting zeta zeros through primes and subfields](number-theory/analytic/zeta-detection/README.md)

Compare octave samples, exact powers of two and local prime data for Dirichlet zeros. For Galois extensions, begin with split-torus detection in characteristic three. The PSL₂ papers give optimal field counts and a divisibility obstruction. The virtual characters alone do not exhibit a missed zero. Fibonacci bounds address alternating groups.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8467552-08:00 | `dirichlet_zeros_from_sparse_primes.zip` | [Dirichlet zeros from one prime count per octave](number-theory/analytic/zeta-detection/prime-octaves/README.md) · [Signed zero ordinates from one real moment sequence](number-theory/analytic/zeta-detection/one-filter/README.md) · [Sharp endpoints from sparse spectral moments](analysis/spectral-moments/spectral-moment-endpoints/README.md) · [Prime-power bias and real critical points of Ramanujan’s L-function](number-theory/analytic/ramanujan-l-functions/ramanujan-prime-bias/README.md) · [Shared material](source-manifests/bundles/dirichlet_zeros_from_sparse_primes/README.md) |
| 2026-12-16 09:18:57.8931735-08:00 | `local_prime_spectrum.zip` | [Local recovery of Dirichlet zeros from primes](number-theory/analytic/zeta-detection/local_prime_spectrum/README.md) |
| 2026-12-16 09:18:57.9569925-08:00 | `proveit_research_extensions_2026-11-29.zip` | [Fibonacci multiplicity bounds for detecting subfields](number-theory/analytic/zeta-detection/fibonacci-detectors/README.md) · [Conditioned spectral sums and gamma approximation](number-theory/analytic/zeta-zero-statistics/spectral-conditioning/README.md) · [Shared material](source-manifests/bundles/proveit_research_extensions_2026-11-29/README.md) |
| 2026-12-16 09:18:57.9649974-08:00 | `psl2_zeta_detectors.zip` | [Optimal subfields for detecting zeros in PSL₂ extensions](number-theory/analytic/zeta-detection/psl2_zeta_detectors/README.md) |
| 2026-12-16 09:18:58.0438151-08:00 | `torus_zero_detection.zip` | [Detecting Dedekind zeta zeros in torus fixed fields](number-theory/analytic/zeta-detection/torus_zero_detection/README.md) |

#### [Distinguishing complete Euler factors](number-theory/analytic/euler-agreement/README.md)

Start with the fixed-degree minima and isolation results. For a fixed finite abelian character group and unrestricted degree, find the saturation density and the first degree attaining it. The accumulation and query papers address limit points and finite comparisons.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8502294-08:00 | `euler_agreement_and_fourier_zeros.zip` | [Sharp Euler-factor disagreement in consecutive dimensions](number-theory/analytic/euler-agreement/consecutive-dimensions/README.md) · [Study 305 · Hardness of finding the nearest torus eigenfunction zero](analysis/fourier-support/nearest-zero-hardness/README.md) · [Shared material](source-manifests/bundles/euler_agreement_and_fourier_zeros/README.md) |
| 2026-12-16 09:18:57.8522294-08:00 | `euler_factor_density_spectra.zip` | [Accumulation of Artin local-factor densities](number-theory/analytic/euler-agreement/artin-density-spectrum/README.md) · [Accumulation of Dirichlet Euler-factor densities](number-theory/analytic/euler-agreement/dirichlet-density-spectrum/README.md) · [Shared material](source-manifests/bundles/euler_factor_density_spectra/README.md) |
| 2026-12-16 09:18:57.8532299-08:00 | `euler_gap_research.zip` | [Isolation of the minimum Euler-factor disagreement](number-theory/analytic/euler-agreement/euler_gap_research/README.md) |
| 2026-12-16 09:18:57.8542302-08:00 | `euler_packets_and_fourier_forests.zip` | [Study 306 · Query complexity of comparing Euler packets](number-theory/analytic/euler-agreement/euler-packet-queries/README.md) · [Exact peaks of Hadamard networks on forests](combinatorics-and-probability/hadamard-networks/hadamard-forest-peaks/README.md) · [Shared material](source-manifests/bundles/euler_packets_and_fourier_forests/README.md) |
| 2026-12-16 09:18:57.9536580-08:00 | `proveit_new_results_2026-11-29.zip` | [Exact Euler-factor agreement for finite abelian character groups](number-theory/analytic/euler-agreement/abelian-saturation/README.md) · [Three detection laws for finite-field cycle observations](combinatorics-and-probability/symplectic-observations/symplectic-trichotomy/README.md) · [The sharp fourth-root loss in spectral variance inversion](number-theory/analytic/zeta-zero-statistics/tauberian-sharpness/README.md) · [Shared material](source-manifests/bundles/proveit_new_results_2026-11-29/README.md) |

#### [Reconstruction from prime samples](number-theory/analytic/prime-recovery/README.md)

Compare magnitude recovery and severe erasures before allowing sparse mixtures. For mixtures the small-bias population under Dirichlet GRH permits sampling without replacement. Check the decoding cost and the subgroup obstruction separately. Fourier sampling at prime logarithms instead concerns a general measure and the tail conditions for recovering it.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8405037-08:00 | `dirichlet_magnitude_recovery.zip` | [Study 304 · Dirichlet characters from sparse magnitude samples](number-theory/analytic/prime-recovery/dirichlet_magnitude_recovery/README.md) |
| 2026-12-16 09:18:57.9056338-08:00 | `magnitude_rigidity_2026-11-29.zip` | [Dirichlet magnitudes after almost complete erasure](number-theory/analytic/prime-recovery/magnitude_rigidity_2026-11-29/README.md) |

#### [Statistical observations of zeta zeros](number-theory/analytic/zeta-zero-statistics/README.md)

Start with the Gaussian paths and observation windows. For sharp counts from variance use the fourth-root obstruction. For inverse-square weights compare coordinate sampling with the critical block size in the conditioned gamma approximation. Use the gamma model for a late mass quantile and compare its displaced median with Study 70 on general spectra. For a fixed sample size, separate the first omitted zero, typical height and last selected zero. The extreme processes become independent after conditioning.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8414862-08:00 | `dirichlet_prime_observation_threshold.zip` | [Observation thresholds for Gaussian paths from Dirichlet zeros](number-theory/analytic/zeta-zero-statistics/dirichlet_prime_observation_threshold/README.md) |
| 2026-12-16 09:18:57.8434858-08:00 | `dirichlet_zero_staircase.zip` | [A staircase in Dirichlet zero energies](number-theory/analytic/zeta-zero-statistics/dirichlet_zero_staircase/README.md) |
| 2026-12-16 09:18:57.8622292-08:00 | `first_differing_prime_and_companion_theorems.zip` | [The first differing prime as an observation horizon](number-theory/analytic/zeta-zero-statistics/observation-horizon/README.md) · [Prime powers in the covariation of a Gaussian zeta path](number-theory/analytic/zeta-zero-statistics/stationary-zeta-path/README.md) · [A conic proof of the three-dimensional Cayley minimum](combinatorics-and-probability/cayley-graphs/cayley-conic-minimum/README.md) · [Quantum codes from quadratic residues of small primes](physics/prime-quantum-codes/prime-graph-states/README.md) · [Shared material](source-manifests/bundles/first_differing_prime_and_companion_theorems/README.md) |
| 2026-12-16 09:18:57.8783886-08:00 | `grh_shrinking_phase_windows.zip` | [Zeros and poles in shrinking prime-phase windows](number-theory/analytic/zeta-zero-statistics/grh_shrinking_phase_windows/README.md) |
| 2026-12-16 09:18:57.9777893-08:00 | `riemann_zero_quantile_transition.zip` | [Displaced mass quantiles for Riemann zeros](number-theory/analytic/zeta-zero-statistics/zero_quantiles/README.md) |
| 2026-12-16 09:18:58.0496289-08:00 | `zeta_selection_research.zip` | [Three scales for inverse-square sampling of Riemann zeros](number-theory/analytic/zeta-zero-statistics/zeta_selection/README.md) |

#### [Theta signs and central derivative matrices](number-theory/analytic/theta-inertia/README.md)

Begin with the leading threshold for the first negative eigenvalue. The inertia curve recovers the sign intervals by Abel inversion. For finer asymptotics use the log log m correction and the finite checks at conductor 53.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8813908-08:00 | `hankel_threshold_second_term.zip` | [The second term in the Hankel negativity threshold](number-theory/analytic/theta-inertia/hankel_threshold_second_term/README.md) |
| 2026-12-16 09:18:58.0418161-08:00 | `theta_inertia_and_lorentz_degree.zip` | [Theta signs from the inertia of central derivative matrices](number-theory/analytic/theta-inertia/theta-inertia/README.md) · [An endpoint formula for the Lorentz degree of scaled Chebyshev polynomials](analysis/lorentz-degree/chebyshev-lorentz/README.md) · [Shared material](source-manifests/bundles/theta_inertia_and_lorentz_degree/README.md) |

#### [Prime-power bias and Ramanujan’s L-function](number-theory/analytic/ramanujan-l-functions/README.md)

Begin with the negative weighted sum at each dilation. The gamma comparison leads to total positivity and the classification of real critical points.

These papers arrived in mixed sources. Follow the [topic guide](number-theory/analytic/ramanujan-l-functions/README.md) or [paper index](source-manifests/bundle-papers.tsv) to their entries.

#### [Record discrepancies in prime races](number-theory/analytic/prime-races/README.md)

Start with global recurrence for prime powers. The cusp and prime-only conductor papers turn small changes of scale into a test for a single changing prime-power coordinate. The reflected tables identify prime-power quotients, and the split-prime deficit profile recovers four abelian field invariants.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.9261410-08:00 | `prime_deficit_research.zip` | [Split-prime deficits and the root discriminant](number-theory/analytic/prime-races/prime_deficit_research/README.md) |
| 2026-12-16 09:18:57.9271454-08:00 | `prime_divisibility_profile_2026-11-28.zip` | [Prime-power divisibility from extremal discrepancies](number-theory/analytic/prime-races/prime_divisibility_profile/README.md) |
| 2026-12-16 09:18:57.9291449-08:00 | `prime_extremal_cusps.zip` | [Conductor cusps in extremal prime remainders](number-theory/analytic/prime-races/prime_extremal_cusps/README.md) |
| 2026-12-16 09:18:57.9321450-08:00 | `prime_race_conductors.zip` | [Prime-only races and the conductor cusp](number-theory/analytic/prime-races/prime_race_conductors/README.md) |
| 2026-12-16 09:18:57.9331454-08:00 | `prime_race_rigidity.zip` | [Record prime excess and global recurrence](number-theory/analytic/prime-races/prime_race_rigidity/README.md) |

#### [Positive averages and covariance of prime errors](number-theory/analytic/prime-averages/README.md)

For sparse balancing, read the Laplace-transform estimate before its application to d residue classes and the sharpness example. For quadratic twists, start with the covariance kernel at bounded separations, then the stronger estimate for filters whose coefficients sum to zero.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.9997909-08:00 | `sharp_prime_balance.zip` | [Sparse positive averages of prime-counting errors](number-theory/analytic/prime-averages/positive_balance/README.md) |
| 2026-12-16 09:18:58.0458149-08:00 | `twist_covariance_research.zip` | [A uniform covariance floor for quadratic-twist prime errors](number-theory/analytic/prime-averages/twist_covariance_research/README.md) |

#### [Disjoint prime products and finite group allocations](number-theory/analytic/prime-products/README.md)

Read residue profiles for the limiting laws and fixed quotas for the improved error and covariance correction. The cutoff law treats a growing number of boxes. Positive matrix lifts use disjoint prime factors to realize an invertible matrix with a squarefree determinant.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.9301456-08:00 | `prime_matrix_lifts_2026-11-28.zip` | [Positive matrix lifts with smooth squarefree determinants](number-theory/analytic/prime-products/prime_matrix_lifts/README.md) |
| 2026-12-16 09:18:57.9311452-08:00 | `prime_product_cutoff.zip` | [A cutoff law for simultaneous prime products](number-theory/analytic/prime-products/prime_product_cutoff/README.md) |
| 2026-12-16 09:18:57.9361497-08:00 | `proveit-research-results.zip` | [Removing fixed quotas from finite abelian sums](number-theory/analytic/prime-products/fixed-quotas/README.md) · [Residue profiles of disjoint products of small primes](number-theory/analytic/prime-products/prime-quota-profiles/README.md) · [Minimum outdegrees of periodic Cayley walks](combinatorics-and-probability/cayley-graphs/periodic-cayley-walks/README.md) · [Shared material](source-manifests/bundles/proveit-research-results/README.md) |

### [Quadratic forms and number fields](number-theory/number-fields/README.md)

#### [Prime values of quadratic expressions and sums of three squares](number-theory/number-fields/quadratic-forms/README.md)

For prime values, compare problem 1140, which allows zero and varies the coefficient, with problem 1141, which requires a positive argument coprime to the target. For representations, read the positivity classification before the stronger distinctness requirement. The large-number bounds have different Riemann hypothesis assumptions.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:53.4643924-08:00 | `erdos1140_package` | [Erdős problem 1140 and prime values of n − ax²](number-theory/number-fields/quadratic-forms/erdos1140_package/README.md) |
| 2026-12-03 10:51:53.4805554-08:00 | `erdos1141_package` | [Erdős problem 1141 and square-prime integers](number-theory/number-fields/quadratic-forms/erdos1141_package/README.md) |
| 2026-12-03 10:51:53.5925818-08:00 | `three_distinct_squares_package` | [Three distinct positive squares and Shallit’s conjecture](number-theory/number-fields/quadratic-forms/three_distinct_squares_package/README.md) |
| 2026-12-03 10:51:53.6079718-08:00 | `three_squares_package` | [Which integers are sums of three positive squares?](number-theory/number-fields/quadratic-forms/three_squares_package/README.md) |

#### [Class numbers, discriminants and Artin L-functions](number-theory/number-fields/class-numbers/README.md)

Begin with the Artin formalism paper for the reach of the Hecke hypotheses, then read the CM finiteness theorem or the small-class-number census for real quadratic fields. For cubic fields, distinguish the nearby-discriminant construction from the shared discriminants of elliptic curves and cubic fields.

The caliber census gives individual discriminants through 1,000 reduced forms. For inequalities uniform in the prime conductor, read the monotonicity result beginning at p = 19.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:53.3454370-08:00 | `artin-real-cm` | [Artin L-functions of totally real and CM fields](number-theory/number-fields/class-numbers/artin-real-cm/README.md) |
| 2026-12-03 10:51:53.4168874-08:00 | `common_discriminant_research` | [Shared discriminants of elliptic curves and unramified towers](number-theory/number-fields/class-numbers/common_discriminant_research/README.md) |
| 2026-12-03 10:51:53.4334266-08:00 | `cubic_class_number_clusters` | [Independent class-number contrasts among nearby cubic fields](number-theory/number-fields/class-numbers/cubic_class_number_clusters/README.md) |
| 2026-12-03 10:51:53.4446672-08:00 | `erd_class_numbers_2026-12-01` | [Small class numbers of extended Richaud–Degert fields](number-theory/number-fields/class-numbers/erd_class_numbers_2026-12-01/README.md) |
| 2026-12-03 10:51:53.5327184-08:00 | `stark-cm-class-numbers` | [Effective finiteness for CM fields of fixed class number](number-theory/number-fields/class-numbers/stark-cm-class-numbers/README.md) |
| 2026-12-16 09:18:57.8344856-08:00 | `caliber_problem.zip` | [Real quadratic fields of caliber at most 1,000](number-theory/number-fields/class-numbers/caliber_problem/README.md) |
| 2026-12-16 09:18:57.8713888-08:00 | `first_factor_monotone_2026-11-29.zip` | [Monotonicity of the first factor of cyclotomic class numbers](number-theory/number-fields/class-numbers/first_factor_monotone/README.md) |

#### [Arithmetic equivalence and distinguishing primes](number-theory/number-fields/arithmetic-equivalence/README.md)

For effective tests, begin with the second-moment argument, then add a prescribed progression or recover conditional Frobenius moments. Check the relevant extended Riemann hypotheses. For extremal densities, read the two-field prime-power equality criterion before the partial-spread construction for families. The sextic thresholds are unconditional.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:54.7282709-08:00 | `arithmetic_equivalence` | [Arithmetic equivalence from small primes](number-theory/number-fields/arithmetic-equivalence/arithmetic_equivalence/README.md) |
| 2026-12-03 10:51:54.7444709-08:00 | `distinguishing_primes_and_binary_automata` | [Minimal prime discrepancy between number fields](number-theory/number-fields/arithmetic-equivalence/distinguishing-primes/README.md) · [Study 269 · Binary cycles with one branching transition](complexity-theory/computation-and-information/models-and-reductions/binary-cycle-liveness/README.md) · [Shared material](source-manifests/bundles/distinguishing_primes_and_binary_automata/README.md) |
| 2026-12-03 10:51:54.7824683-08:00 | `extremal_prime_families` | [Families with extremal prime-splitting discrepancy](number-theory/number-fields/arithmetic-equivalence/extremal_prime_families/README.md) |
| 2026-12-03 10:51:54.8066848-08:00 | `frobenius_prime_certificates` | [Frobenius moment certificates from small primes](number-theory/number-fields/arithmetic-equivalence/frobenius_prime_certificates/README.md) |
| 2026-12-03 10:51:54.8422900-08:00 | `prime_fingerprints` | [Distinguishing fields in a prescribed progression](number-theory/number-fields/arithmetic-equivalence/prime_fingerprints/README.md) |
| 2026-12-03 10:51:55.2392770-08:00 | `sextic-prime-densities` | [Sharp density thresholds for sextic fields](number-theory/number-fields/arithmetic-equivalence/sextic-prime-densities/README.md) |

#### [Prime splitting, field recovery and preimage trees](number-theory/number-fields/prime-splitting/README.md)

Start with the one-occurrence Gumbel law before the partial-coverage paper, whose supplied folder time is earlier. Compare the Poisson-process and gamma waiting-time proofs of the repeated-coverage threshold. The covering-array paper combines repetitions and subsets. For quadratic dynamics, study the single preimage tree before forests conditioned on a growing split level.

Compare direct observations of splitting types with the weighted-sum theorem. In the latter, start with square-root separation in each large dyadic interval and then pass to sparse complete sampling blocks to recover the field and all nontrivial zero multiplicities.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:54.8248461-08:00 | `partial_prime_splitting_research` | [Partial splitting patterns and common shocks](number-theory/number-fields/prime-splitting/partial_prime_splitting_research/README.md) |
| 2026-12-03 10:51:54.8666613-08:00 | `prime_splitting_gumbel_research` | [Collecting simultaneous splitting patterns in quartic fields](number-theory/number-fields/prime-splitting/prime_splitting_gumbel_research/README.md) |
| 2026-12-03 10:51:54.8894089-08:00 | `prime_splitting_transition` | [The transition for repeated splitting patterns](number-theory/number-fields/prime-splitting/prime_splitting_transition/README.md) |
| 2026-12-03 10:51:55.1526795-08:00 | `quadratic_preimage_trees` | [Quadratic preimage trees at primes](number-theory/number-fields/prime-splitting/quadratic_preimage_trees/README.md) |
| 2026-12-03 10:51:55.1824134-08:00 | `repeated_prime_splitting` | [Gamma waiting times for repeated prime splitting](number-theory/number-fields/prime-splitting/repeated_prime_splitting/README.md) |
| 2026-12-03 10:51:55.2082077-08:00 | `robust_prime_fingerprints` | [Robust identification from splitting fingerprints](number-theory/number-fields/prime-splitting/robust_prime_fingerprints/README.md) |
| 2026-12-03 12:39:35.9227598-08:00 | `prime_covering_transition` | [Repeated coverage of partial prime-splitting patterns](number-theory/number-fields/prime-splitting/prime_covering_transition/README.md) |
| 2026-12-16 09:18:58.0368162-08:00 | `split-prime-recovery.zip` | [Recovering Galois fields from sparse split-prime sums](number-theory/number-fields/prime-splitting/split-prime-recovery/README.md) |

#### [Primitive roots, multiplicative orders and rational rotations](number-theory/number-fields/primitive-roots/README.md)

Begin with the applications to Queneau numbers, shuffles and cyclic numbers. The progression paper makes one common difference a primitive root modulo every term. For a different ambient group, follow the norm-one construction and its split and inert prime densities under the stated zeta hypothesis.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:55.2552507-08:00 | `simultaneous_primitive_rotations` | [Simultaneous primitive roots on rational tori](number-theory/number-fields/primitive-roots/simultaneous_primitive_rotations/README.md) |
| 2026-12-03 10:51:55.6344231-08:00 | `prime_progressions_research` | [Prime progressions with a common primitive root](number-theory/number-fields/primitive-roots/prime_progressions_research/README.md) |

### [Local fields and p-adic polynomials](number-theory/local-fields/README.md)

#### [Geometric roots of sparse p-adic polynomials](number-theory/local-fields/padic-geometric-roots/README.md)

Begin with residue multiplicities and the first digit jump, then the attainable spectrum and prime-square threshold. Dilation at the first two cyclotomic boundaries extends to every boundary. The digit scan, first scalar failure and short moment test explain the deeper maximum. One exchanged exponent and one exceptional exponent illustrate different support constraints.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.9114061-08:00 | `padic-all-boundaries.zip` | [Exact sparse root counts at every cyclotomic boundary](number-theory/local-fields/padic-geometric-roots/padic-all-boundaries/README.md) |
| 2026-12-16 09:18:57.9134059-08:00 | `padic-boundary-spectrum.zip` | [Attainable counts at the closed exponential boundary](number-theory/local-fields/padic-geometric-roots/padic-boundary-spectrum/README.md) |
| 2026-12-16 09:18:57.9134059-08:00 | `padic-closed-boundary.zip` | [Residue multiplicities and the first boundary jump](number-theory/local-fields/padic-geometric-roots/padic-closed-boundary/README.md) |
| 2026-12-16 09:18:57.9144060-08:00 | `padic-exact-digit-scan.zip` | [A digit scan for sparse p-adic root maxima](number-theory/local-fields/padic-geometric-roots/padic-exact-digit-scan/README.md) |
| 2026-12-16 09:18:57.9164059-08:00 | `padic-first-scalar-failure.zip` | [The first failure of the digit-weight cutoff](number-theory/local-fields/padic-geometric-roots/padic-first-scalar-failure/README.md) |
| 2026-12-16 09:18:57.9174065-08:00 | `padic-one-exchange.zip` | [Changing one exponent in a consecutive support](number-theory/local-fields/padic-geometric-roots/padic-one-exchange/README.md) |
| 2026-12-16 09:18:57.9184062-08:00 | `padic-pure-dilation.zip` | [Dilation at the first two cyclotomic boundaries](number-theory/local-fields/padic-geometric-roots/padic-all-boundaries/README.md) |
| 2026-12-16 09:18:57.9194061-08:00 | `padic-short-moment-window.zip` | [Study 309 · A short moment window for sparse p-adic root counts](number-theory/local-fields/padic-geometric-roots/padic-short-moment-window/README.md) |
| 2026-12-16 09:18:57.9224092-08:00 | `padic-square-threshold.zip` | [The first prime-square jump at the closed boundary](number-theory/local-fields/padic-geometric-roots/padic-square-threshold/README.md) |
| 2026-12-16 09:18:57.9451497-08:00 | `proveit_graph_detection_and_padic_roots.zip` | [Simultaneous p-adic root maxima for an exceptional exponent](number-theory/local-fields/padic-geometric-roots/exceptional-exponent/README.md) · [Testing dependence in symplectic pairings on sparse graphs](combinatorics-and-probability/symplectic-observations/symplectic-girth/README.md) · [Shared material](source-manifests/bundles/proveit_graph_detection_and_padic_roots/README.md) |

#### [Sparse p-adic roots over a prescribed field](number-theory/local-fields/padic-split-roots/README.md)

For odd primes move from the cubic to the fourth-power range and then to prime-power windows. The window formula reaches p⁵−5 terms for p ≥ 11. Consult the earlier papers for smaller primes, and the binary calculation for the gap already at four terms.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.9124060-08:00 | `padic-binary-field.zip` | [Sparse roots over the 2-adic ground field](number-theory/local-fields/padic-split-roots/padic-binary-field/README.md) |
| 2026-12-16 09:18:57.9184062-08:00 | `padic-prescribed-field.zip` | [Sparse root maxima over the p-adic numbers for odd primes](number-theory/local-fields/padic-split-roots/padic-prescribed-field/README.md) |
| 2026-12-16 09:18:57.9204056-08:00 | `padic-split-fourth.zip` | [Splitting witnesses through the fourth-power range](number-theory/local-fields/padic-split-roots/padic-split-fourth/README.md) |
| 2026-12-16 09:18:57.9204056-08:00 | `padic-split-window.zip` | [Exact split root maxima in prime-power windows](number-theory/local-fields/padic-split-roots/padic-split-window/README.md) |

#### [Simultaneous specialization at p-power torsion](number-theory/local-fields/torsion-specialization/README.md)

Start with the fixed-loss bound of order Bⁿ for n polynomials. Vary the tolerance to see the large-loss endpoint, then compare unequal budgets and the extensions to power series, several variables and Lubin–Tate torsion.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:58.0007958-08:00 | `sharp_torsion_selection_research.zip` | [Optimal order bounds for simultaneous torsion specialization](number-theory/local-fields/torsion-specialization/torsion_selection/README.md) |

#### [Divisibility of invariant derivatives](number-theory/local-fields/invariant-derivatives/README.md)

At height two, compare the operator bound with the polynomial attaining it at all orders. Then read the finite-height congruences and the application to split and inert primes.

These papers arrived in mixed sources. Follow the [topic guide](number-theory/local-fields/invariant-derivatives/README.md) or [paper index](source-manifests/bundle-papers.tsv) to their entries.

### [Singular moduli and sparse relations](number-theory/singular-moduli/README.md)

#### [Sparse annihilators of singular moduli](number-theory/singular-moduli/sparse-relations/README.md)

Begin with the rational census of 95 of the 101 class-number-six orders. Continue through the quadratic and cubic subfields and then arbitrary coefficient fields. For relative degree four, the 11,841-order analysis precedes the 53,862-order theorem and its supplement through class number 100. For dyadic conductors, start with exact supports along the fixed-cubic subsequence. Factorial cuts enlarge this to density statements, then the deficit law quantifies missed cases. Restricting to powers divisible by 91 certifies the first 3,688,964 indices.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8467552-08:00 | `dyadic-cm-exact-support-for-powers.zip` | [Exact sparse supports for powers at dyadic CM conductors](number-theory/singular-moduli/sparse-relations/dyadic-cm-exact-support-for-powers/README.md) |
| 2026-12-16 09:18:57.8552298-08:00 | `factorial-cut-density-and-fixed-cubics.zip` | [Factorial cuts for singular moduli over two fixed cubics](number-theory/singular-moduli/sparse-relations/factorial-cut-density-and-fixed-cubics/README.md) |
| 2026-12-16 09:18:57.8562294-08:00 | `factorial-excess-and-support-deficit.zip` | [Limiting laws for sparse support deficits](number-theory/singular-moduli/sparse-relations/factorial-excess-and-support-deficit/README.md) |
| 2026-12-16 09:18:57.8713888-08:00 | `fixed-cubic-exact-sparse-support.zip` | [Three exact support sizes over a fixed cubic field](number-theory/singular-moduli/sparse-relations/fixed-cubic-exact-sparse-support/README.md) |
| 2026-12-16 09:18:57.9669961-08:00 | `quartic-five-terms-through-class-number-100.zip` | [Five terms in relative degree four through class number 100](number-theory/singular-moduli/sparse-relations/quartic-five-terms-through-class-number-100/README.md) |
| 2026-12-16 09:18:57.9679974-08:00 | `quartic-sparse-support-11841-orders.zip` | [Five terms for 11,841 orders of class number two modulo four](number-theory/singular-moduli/sparse-relations/quartic-sparse-support-11841-orders/README.md) |
| 2026-12-16 09:18:57.9689975-08:00 | `quartic-sparse-support-53862-orders.zip` | [Relative quartic support for 53,862 imaginary quadratic orders](number-theory/singular-moduli/sparse-relations/quartic-sparse-support-53862-orders/README.md) |
| 2026-12-16 09:18:57.9893009-08:00 | `sextic-coefficient-field-census.zip` | [Coefficient subfields for all 101 class-number-six orders](number-theory/singular-moduli/sparse-relations/sextic-coefficient-field-census/README.md) |
| 2026-12-16 09:18:57.9902730-08:00 | `sextic-sparse-census.zip` | [Three more rational support minima at class number six](number-theory/singular-moduli/sparse-relations/sextic-sparse-census/README.md) |
| 2026-12-16 09:18:57.9972710-08:00 | `sextic-sparse-support-arbitrary-fields.zip` | [Arbitrary coefficient fields at class number six](number-theory/singular-moduli/sparse-relations/sextic-sparse-support-arbitrary-fields/README.md) |

#### [Six-power independence at five exceptional discriminants](number-theory/singular-moduli/sextic-gaps/README.md)

Start with the paired −339 and −348 study. Follow the parity result at −432 with the common 3-adic test at −432 and −1323. Compare the different 4–1–1 restriction at −675, then read the free-exponent argument. The final block results allow width 128 at every gap at −1323 and width 64 at −675.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:58.0017958-08:00 | `smd1323-and-432-three-adic.zip` | [A common 3-adic test at −432 and −1323](number-theory/singular-moduli/sextic-gaps/smd1323-and-432-three-adic/README.md) |
| 2026-12-16 09:18:58.0017958-08:00 | `smd339-348-six-power-certificates.zip` | [Local independence certificates at −339 and −348](number-theory/singular-moduli/sextic-gaps/smd339-348-six-power-certificates/README.md) |
| 2026-12-16 09:18:58.0078210-08:00 | `smd432-1323-translated-blocks.zip` | [Counting dependent block translations at −432 and −1323](number-theory/singular-moduli/sextic-gaps/smd432-1323-translated-blocks/README.md) |
| 2026-12-16 09:18:58.0098170-08:00 | `smd432-parity-and-span.zip` | [Parity and unique completion at −432](number-theory/singular-moduli/sextic-gaps/smd432-parity-and-span/README.md) |
| 2026-12-16 09:18:58.0128179-08:00 | `smd675-1323-arbitrary-gaps.zip` | [One free exponent at −675 and −1323](number-theory/singular-moduli/sextic-gaps/smd675-1323-arbitrary-gaps/README.md) |
| 2026-12-16 09:18:58.0178179-08:00 | `smd675-all-consecutive-splits.zip` | [All five consecutive gap positions at −675](number-theory/singular-moduli/sextic-gaps/smd675-all-consecutive-splits/README.md) |
| 2026-12-16 09:18:58.0198179-08:00 | `smd675-three-adic-and-span.zip` | [The 4–1–1 residue condition at −675](number-theory/singular-moduli/sextic-gaps/smd675-three-adic-and-span/README.md) |

#### [Six powers of a singular modulus at discriminant −87](number-theory/singular-moduli/discriminant-87/README.md)

For local arguments, follow the 2-adic obstruction with unit steps modulo 504, then the nonunit extension and the simultaneous three-prime obstruction. The fourth-power result feeds the exact coverage census. For gaps, start with full span 320, then read the two-sided outliers, two triples, lower pair and lower quartet in that order. Together they cover all five gap positions at block width 20.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:58.0214863-08:00 | `smd87-fourth-powers.zip` | [Fourth powers and balanced residue pairs at −87](number-theory/singular-moduli/discriminant-87/smd87-fourth-powers/README.md) |
| 2026-12-16 09:18:58.0224905-08:00 | `smd87-local-obstruction.zip` | [An exact 2-adic zero in an independent family at −87](number-theory/singular-moduli/discriminant-87/smd87-local-obstruction/README.md) |
| 2026-12-16 09:18:58.0238074-08:00 | `smd87-pair-quartet.zip` | [A lower pair and upper quartet at −87](number-theory/singular-moduli/discriminant-87/smd87-pair-quartet/README.md) |
| 2026-12-16 09:18:58.0258117-08:00 | `smd87-progression.zip` | [Progression slots with nonunit steps at −87](number-theory/singular-moduli/discriminant-87/smd87-progression/README.md) |
| 2026-12-16 09:18:58.0268117-08:00 | `smd87-quartet-pair.zip` | [A lower quartet and upper pair at −87](number-theory/singular-moduli/discriminant-87/smd87-quartet-pair/README.md) |
| 2026-12-16 09:18:58.0278118-08:00 | `smd87-span-gap.zip` | [Full span 320 and a free upper exponent at −87](number-theory/singular-moduli/discriminant-87/smd87-span-gap/README.md) |
| 2026-12-16 09:18:58.0288120-08:00 | `smd87-three-prime-census.zip` | [Exact coverage of three-prime tests at −87](number-theory/singular-moduli/discriminant-87/smd87-three-prime-census/README.md) |
| 2026-12-16 09:18:58.0298123-08:00 | `smd87-three-prime-limit.zip` | [Simultaneous finite-precision failure at 2, 3 and 5 for −87](number-theory/singular-moduli/discriminant-87/smd87-three-prime-limit/README.md) |
| 2026-12-16 09:18:58.0308121-08:00 | `smd87-three-primes.zip` | [Unit-step progressions modulo 504 at −87](number-theory/singular-moduli/discriminant-87/smd87-three-primes/README.md) |
| 2026-12-16 09:18:58.0318121-08:00 | `smd87-two-sided-outliers.zip` | [A free exponent at either end of the support at −87](number-theory/singular-moduli/discriminant-87/smd87-two-sided-outliers/README.md) |
| 2026-12-16 09:18:58.0338113-08:00 | `smd87-two-triple.zip` | [Two triples with an unrestricted middle gap at −87](number-theory/singular-moduli/discriminant-87/smd87-two-triple/README.md) |

### [Diophantine geometry](number-theory/diophantine-geometry/README.md)

#### [Rational solutions, local solvability and cubic covers](number-theory/diophantine-geometry/rational-points/README.md)

Start with the smooth octic construction, then choose the degree-one zero-cycle or good-reduction variant. For sparse equations compare the local–global reduction with the bijective circuit construction. For cubic covers distinguish lifting individual points from finding a completely split rational fiber.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:53.7170686-08:00 | `diophantine_geometry` | [Point-preserving smooth octics and integral quintics](number-theory/diophantine-geometry/rational-points/diophantine_geometry/README.md) |
| 2026-12-03 10:51:53.7701277-08:00 | `elliptic_lifting` | [Lifting rational points through smooth octic cubic covers](number-theory/diophantine-geometry/rational-points/elliptic_lifting/README.md) |
| 2026-12-03 10:51:53.8213761-08:00 | `local_global_undecidability` | [Local solubility and sparse quadratic intersections](number-theory/diophantine-geometry/rational-points/local_global_undecidability/README.md) |
| 2026-12-03 10:51:54.0719798-08:00 | `rational_point_universality` | [Point-preserving octics with a zero-cycle of degree one](number-theory/diophantine-geometry/rational-points/rational_point_universality/README.md) |
| 2026-12-03 10:51:54.1055307-08:00 | `rational_point_universality_2` | [Universality over subrings with good reduction](number-theory/diophantine-geometry/rational-points/rational_point_universality_2/README.md) |
| 2026-12-03 10:51:54.1984774-08:00 | `sparse_rational_points` | [Parsimonious sparse quadratic presentations](number-theory/diophantine-geometry/rational-points/sparse_rational_points/README.md) |
| 2026-12-03 10:51:54.2240692-08:00 | `totally_real_cubic_splitting` | [Undecidable splitting of totally real cubic covers](number-theory/diophantine-geometry/rational-points/totally_real_cubic_splitting/README.md) |

#### [Undecidability and counting of integral points](number-theory/diophantine-geometry/integral-points/README.md)

Begin with single-fold witnesses on smooth quartics and the weak-approximation construction. For finite loci, compare the rational quintics, the Brauer–Manin example and the second-point problem before the noncomputable cardinality bounds. For infinite loci see the Veronese orbit paper in the four-article collection.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:53.7321550-08:00 | `diophantine_universality_smooth_quartics` | [Smooth quartics beyond Brauer–Manin obstructions](number-theory/diophantine-geometry/integral-points/diophantine_universality_smooth_quartics/README.md) |
| 2026-12-03 10:51:53.7866133-08:00 | `finite_integral_points_noncomputable` | [Noncomputable cardinalities of finite integral loci](number-theory/diophantine-geometry/integral-points/finite_integral_points_noncomputable/README.md) |
| 2026-12-03 10:51:53.8492352-08:00 | `mathematical_research_notes` | [Infinitely many integral points and Veronese orbit intersections](number-theory/diophantine-geometry/integral-points/integral-orbits/README.md) · [Study 301 · Connected correlations of stationary Gaussian squares](complexity-theory/hardness-and-inference/inference-hardness/stationary-cumulants/README.md) · [Splitting laws independent of Lucas ranks](number-theory/number-fields/prime-splitting/lucas-splitting/README.md) · [The many-color Ramsey multiplicity exponent](ramsey-theory/ramsey-multiplicity/sidorenko-exponent/README.md) · [Shared material](source-manifests/bundles/mathematical_research_notes/README.md) |
| 2026-12-03 10:51:53.9957094-08:00 | `quartic_integral_points` | [Universal integral-point complexity with weak approximation](number-theory/diophantine-geometry/integral-points/quartic_integral_points/README.md) |
| 2026-12-03 10:51:54.1247879-08:00 | `smooth_diophantine_undecidability` | [The second integral point on smooth rational schemes](number-theory/diophantine-geometry/integral-points/smooth_diophantine_undecidability/README.md) |
| 2026-12-03 10:51:54.1466912-08:00 | `smooth_integral_undecidability` | [Finite integral loci on rational quintics](number-theory/diophantine-geometry/integral-points/smooth_integral_undecidability/README.md) |
| 2026-12-03 10:51:54.1602788-08:00 | `smooth_quartic_universality` | [Single-fold witnesses on smooth rational quartics](number-theory/diophantine-geometry/integral-points/smooth_quartic_universality/README.md) |

#### [Polynomial injections and undecidable image membership](number-theory/diophantine-geometry/diophantine-maps/README.md)

Start with the scalar polynomial and the polynomial-time inversion procedure off the squares. For maps of tuples, compare the degree-five birational construction on nonnegative outputs with the degree-three variant allowing signed outputs.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:53.8024844-08:00 | `injective_polynomial_research` | [Polynomial injections with undecidable images](number-theory/diophantine-geometry/diophantine-maps/injective_polynomial_research/README.md) |
| 2026-12-03 10:51:54.2450841-08:00 | `undecidable_polynomial_inversion` | [Inverting injective birational polynomial maps](number-theory/diophantine-geometry/diophantine-maps/undecidable_polynomial_inversion/README.md) |

#### [Rational points on nearly round algebraic spheres](number-theory/diophantine-geometry/algebraic-spheres/README.md)

Begin with the degree-twelve local–global construction and the marked degree-eight sphere. Read their nearly round Hasse extension before the projection-dimension paper, even though the supplied folder times put the latter first. For a degree-one zero-cycle use the index-one octic, and for distances from a pole use the isolation paper.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:53.6705577-08:00 | `ai_math_research_extensions_2026-12-01` | [Near-round octics with a specified rational point](number-theory/diophantine-geometry/algebraic-spheres/near-round-octics/README.md) · [Study 285 · Superlinear gate bounds for highly accurate quantum circuits](complexity-theory/algebra-and-transforms/quantum-computation/accurate-quantum-circuits/README.md) · [Shared material](source-manifests/bundles/ai_math_research_extensions_2026-12-01/README.md) |
| 2026-12-03 10:51:53.6830617-08:00 | `algebraic_spheres_degree12` | [Local–global failure on degree-twelve spheres](number-theory/diophantine-geometry/algebraic-spheres/algebraic_spheres_degree12/README.md) |
| 2026-12-03 10:51:53.9276241-08:00 | `octic_fractal_complexity` | [Fractal dimensions and countability of projected rational loci](number-theory/diophantine-geometry/algebraic-spheres/octic_fractal_complexity/README.md) |
| 2026-12-03 10:51:53.9601953-08:00 | `octic_hasse_and_fractal_closures` | [Local–global failure and fractal closures on nearly round octics](number-theory/diophantine-geometry/algebraic-spheres/octic_hasse_and_fractal_closures/README.md) |
| 2026-12-03 10:51:53.9762389-08:00 | `octic_spheres_research` | [Index-one octics arbitrarily close to the sphere](number-theory/diophantine-geometry/algebraic-spheres/octic_spheres_research/README.md) |
| 2026-12-03 10:51:54.0288140-08:00 | `rational_isolation_research` | [Isolation and exact distances at a marked rational point](number-theory/diophantine-geometry/algebraic-spheres/rational_isolation_research/README.md) |

#### [Rational lines and planes on hypersurfaces](number-theory/diophantine-geometry/rational-subspaces/README.md)

Begin with lines through the origin on quartic graphs for the reduction from rational solvability. Then study the space of planes extending a marked plane on a smooth cubic, where arbitrary projective schemes can occur.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:53.7004649-08:00 | `cubic_plane_universality_2026-12-02` | [Extension schemes of planes on smooth cubics](number-theory/diophantine-geometry/rational-subspaces/cubic_plane_universality_2026-12-02/README.md) |
| 2026-12-03 10:51:54.0519190-08:00 | `rational_lines_undecidability` | [Undecidable rational lines on quartic graphs](number-theory/diophantine-geometry/rational-subspaces/rational_lines_undecidability/README.md) |

### [Elliptic ranks over multiquadratic fields and quadratic twists](number-theory/elliptic-ranks/README.md)

Start with the quadratic-plus-cubic classification, then compare total rank spectra, oracle reconstruction and the census of all subfields. For several curves, the shared cubic constraint explains the simultaneous rank laws. For infinite towers, distinguish prescribed initial splitting from maximal local extensions. The congruent number and perfect matching papers concern densities of twists.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:32.3840120-08:00 | `proved_extensions_rank_and_recombination` | [Elliptic rank spectra over multiquadratic subfields](number-theory/elliptic-ranks/rank-spectrum-deviations/README.md) · [Three entropy scales in biased quantum recombination](physics/quantum-information/biased-recombination/README.md) · [Shared material](source-manifests/bundles/proved_extensions_rank_and_recombination/README.md) |
| 2026-12-03 10:51:54.2887814-08:00 | `consequences_package` | [The density of congruent numbers](number-theory/elliptic-ranks/congruent-density/README.md) · [Queneau numbers, shuffles and cyclic numbers](number-theory/number-fields/primitive-roots/queneau-numbers/README.md) · [Shared material](source-manifests/bundles/consequences_package/README.md) |
| 2026-12-03 10:51:54.3119829-08:00 | `multiquadratic_rank_patterns` | [Minimal elliptic rank patterns in real multiquadratic fields](number-theory/elliptic-ranks/multiquadratic_rank_patterns/README.md) |
| 2026-12-03 10:51:54.3717675-08:00 | `proveit_rank_and_enclosure_2026-12-01` | [Total rank spectra and growth in multiquadratic extensions](number-theory/elliptic-ranks/total-rank-spectra/README.md) · [The sharp modulus for Hilbert–Schmidt enclosure](geometry/ellipsoid-enclosure/enclosure-modulus/README.md) · [Shared material](source-manifests/bundles/proveit_rank_and_enclosure_2026-12-01/README.md) |
| 2026-12-03 10:51:54.5110681-08:00 | `rank_flag_census` | [Study 280 · Rank censuses for all subfields and twists](number-theory/elliptic-ranks/rank_flag_census/README.md) |
| 2026-12-03 10:51:54.5998855-08:00 | `rank_spectra_and_operator_bounds_2026-12-01` | [Numerical-range bounds for divided differences](analysis/numerical-range/divided-differences/README.md) · [Study 274 · Rank spectra and optimal subfield queries](number-theory/elliptic-ranks/rank-spectrum-queries/README.md) · [Shared material](source-manifests/bundles/rank_spectra_and_operator_bounds_2026-12-01/README.md) |
| 2026-12-03 10:51:54.6340548-08:00 | `simultaneous_rank_universality_2026-12-02` | [Study 296 · Simultaneous rank universality and independent sets](number-theory/elliptic-ranks/simultaneous_rank_universality_2026-12-02/README.md) |
| 2026-12-03 10:51:54.6665496-08:00 | `twist-ranks-and-split-forests` | [Quadratic preimage forests below a split level](number-theory/number-fields/prime-splitting/split-preimage-forests/README.md) · [Study 294 · Perfect matchings as simultaneous twist-rank densities](number-theory/elliptic-ranks/twist-rank-densities/README.md) · [Shared material](source-manifests/bundles/twist-ranks-and-split-forests/README.md) |
| 2026-12-03 10:51:54.6915584-08:00 | `universal_arithmetic_tower` | [Universal arithmetic towers and persistent BSD defects](number-theory/elliptic-ranks/universal_arithmetic_tower/README.md) |
| 2026-12-03 10:51:54.7097835-08:00 | `universal_multiquadratic_tower` | [Universal rank growth with Northcott property and local saturation](number-theory/elliptic-ranks/universal_multiquadratic_tower/README.md) |
| 2026-12-03 13:19:12.7708567-08:00 | `simultaneous_multiquadratic_ranks` | [Study 281 · Simultaneous ranks and joint character counts](number-theory/elliptic-ranks/simultaneous_multiquadratic_ranks/README.md) |

### [Rank fluctuations along random subfield flags](number-theory/rank-fluctuations/README.md)

Read the quadratic census before the cubic extension, even though the cubic folder has the earlier supplied timestamp. The cubic term changes the eighth moment from 135 to 1845/16. For the process along a flag, compare the Markov description in the three-paper collection with the full-flag central limit theorem in the two-paper collection.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:54.4865283-08:00 | `proveit_research_extensions_2026-12-01` | [Cubic rank fluctuations and Brownian field flags](number-theory/rank-fluctuations/cubic-rank-fluctuations/README.md) · [Joint density energies in a shared environment](combinatorics-and-probability/random-structures/joint-density-moments/README.md) · [Shared material](source-manifests/bundles/proveit_research_extensions_2026-12-01/README.md) |
| 2026-12-03 10:51:54.5605269-08:00 | `rank_fluctuations_2026-12-01` | [Two quadratic rank laws with identical moments](number-theory/rank-fluctuations/rank_fluctuations_2026-12-01/README.md) |
| 2026-12-03 10:51:55.0296093-08:00 | `proveit_extensions_2026-12-01` | [Critical collision laws for random arithmetic measures](combinatorics-and-probability/random-structures/critical-collisions/README.md) · [Odd-order numerical-range trace formulas](analysis/numerical-range/odd-trace-bounds/README.md) · [Elliptic rank fluctuations along random subfield flags](number-theory/rank-fluctuations/rank-flag-fluctuations/README.md) · [Shared material](source-manifests/bundles/proveit_extensions_2026-12-01/README.md) |
| 2026-12-03 10:51:55.1356217-08:00 | `proveit_fluctuation_theorems_2026-12-01` | [Rank fluctuations over a complete field flag](number-theory/rank-fluctuations/functional-rank-flags/README.md) · [Brownian records at the collision threshold](combinatorics-and-probability/random-structures/collision-records/README.md) · [Shared material](source-manifests/bundles/proveit_fluctuation_theorems_2026-12-01/README.md) |

### [Spanning trees and sandpile ranks in graph towers](number-theory/graph-towers/README.md)

Use the determinant bound before the equality and rigidity cases. Delaying the onset of the growth law in rank three needs max(4, p) bouquet loops. The p(d − 1) threshold concerns vanishing μ and positive λ in rank d. The sandpile period theorem gives a 2p-step threshold over a rank-two, one-vertex base.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8743898-08:00 | `graph_iwasawa_threshold.zip` | [The loop threshold for delayed stabilization in graph towers](number-theory/graph-towers/graph_threshold/README.md) |
| 2026-12-16 09:18:57.8823891-08:00 | `higher_rank_moment_rigidity.zip` | [Rigidity at the higher-rank moment bound](number-theory/graph-towers/higher_rank_moment_rigidity/README.md) |
| 2026-12-16 09:18:57.9075374-08:00 | `moment_rank_breakthrough.zip` | [A sharp rank bound for vanishing moments](number-theory/graph-towers/moment_rank_breakthrough/README.md) |
| 2026-12-16 09:18:57.9767888-08:00 | `rank_three_onset_2026-11-29.zip` | [The loop threshold for delayed stabilization in rank-three graph towers](number-theory/graph-towers/rank_three_onset_2026-11-29/README.md) |
| 2026-12-16 09:18:57.9787888-08:00 | `sandpile_rank_periods.zip` | [Periods of the sandpile rank in abelian graph towers](number-theory/graph-towers/sandpile_rank_periods/README.md) |

### [Random divisors and Poisson–Dirichlet limits](number-theory/divisor-laws/README.md)

For prime predecessors, begin with the logarithmic relation law, then study two divisors of the same integer and the integrability threshold for their ratio. For independent partitions the common intersection collapses at four. For consecutive integers, read the unmarked joint limit and divisor transition before the refinement that records factor counts modulo fixed integers.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:55.2763343-08:00 | `common_divisor_exponents` | [The three-to-four transition for common divisor exponents](number-theory/divisor-laws/common_divisor_exponents/README.md) |
| 2026-12-03 10:51:55.2959093-08:00 | `divisor_phase_transition` | [Logarithmic divisors of consecutive integers](number-theory/divisor-laws/divisor_phase_transition/README.md) |
| 2026-12-03 10:51:55.3175952-08:00 | `divisor_ratio_phase_transition` | [The integrability threshold for divisor ratios](number-theory/divisor-laws/divisor_ratio_phase_transition/README.md) |
| 2026-12-03 10:51:55.3352958-08:00 | `divisor_relation_laws` | [Logarithmic relations among divisors of prime predecessors](number-theory/divisor-laws/divisor_relation_laws/README.md) |
| 2026-12-03 10:51:55.4420159-08:00 | `marked_joint_pd_proof` | [Marked Poisson–Dirichlet limits for consecutive integers](number-theory/divisor-laws/marked_joint_pd_proof/README.md) |

### [Prime progressions, polynomial grids and additive representations](number-theory/prime-patterns/README.md)

Start with short-interval progressions and residue classes. For cubes, compare the doubly logarithmic dimension result with the discriminant-height result, then use the grid-packing theorem for disjoint translates. The prime-power census separately treats representation as a prime plus a multiple of a prime power, with a conditional cutoff and an unconditional finite range.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:55.5194780-08:00 | `prime_constellation_packing` | [Packing intervals with polynomial-difference grids](number-theory/prime-patterns/prime_constellation_packing/README.md) |
| 2026-12-03 10:51:55.5441711-08:00 | `prime_polynomial_cubes` | [Growing Hilbert cubes of split primes in short intervals](number-theory/prime-patterns/prime_polynomial_cubes/README.md) |
| 2026-12-03 10:51:55.5813693-08:00 | `prime_power_cutoffs` | [A prime plus a multiple of a prime power](number-theory/prime-patterns/prime_power_cutoffs/README.md) |
| 2026-12-03 10:51:55.6440392-08:00 | `prime_progressions_short_intervals` | [Prime progressions in short intervals and residue classes](number-theory/prime-patterns/prime_progressions_short_intervals/README.md) |
| 2026-12-03 10:51:55.6921906-08:00 | `split_prime_cubes` | [Split prime cubes at discriminant-dependent height](number-theory/prime-patterns/split_prime_cubes/README.md) |

### [Digits of π and Diophantine approximation](number-theory/pi-digits/README.md)

Start with digit changes. Five parallel studies develop local blocks, hierarchical digits, sparse complexity, sparse blocks and repeated factors. Weighted blocks and common denominators complete the eight source packages used by several later studies. The algebraic-bases paper surveys later results on partial quotients and edits.

| Modified (Pacific) | Original source | Study and reading copies |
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

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-12 10:25:35.2799738-08:00 | `zeta_relations.zip` | [Algebraic relations among Dedekind zeta values](number-theory/periods/zeta_relations/README.md) |
| 2026-12-12 14:44:34.2443070-08:00 | `period_ring.zip` | [The reciprocal of π and the ring of periods](number-theory/periods/reciprocal-pi/README.md) · [Differential independence over a period field](number-theory/periods/relative-periods/README.md) · [Shared material](source-manifests/bundles/period_ring/README.md) |
| 2026-12-12 15:36:09.1927890-08:00 | `period_exponentials.zip` | [Exponentials over the field of periods](number-theory/periods/period_exponentials/README.md) |
| 2026-12-12 15:59:05.2412981-08:00 | `closed_periods.zip` | [Closed periods, weights and modular forms](number-theory/periods/closed_periods/README.md) |
| 2026-12-12 16:20:08.3531664-08:00 | `cm_gamma.zip` | [CM periods and rational gamma values](number-theory/periods/cm_gamma/README.md) |
| 2026-12-12 16:59:30.5866660-08:00 | `period_heights.zip` | [Periods and the rank of Faltings heights](number-theory/periods/period_heights/README.md) |
| 2026-12-12 17:40:17.9068464-08:00 | `implicit_periods.zip` | [Exponential algebraicity of periods](number-theory/periods/implicit_periods/README.md) |
| 2026-12-17 17:18:35.0362009-08:00 | `a198683-schanuel-v3.zip` | [A198683 · Principal power towers of i, three versions in one paper](number-theory/periods/a198683-schanuel/README.md) |

### [The Riemann hypothesis in PRA and iPRA](number-theory/riemann-hypothesis/README.md)

The two source reviews form a sequence. The December 14 review revisits nine tasks from December 13. The December 10 documents study three separate components in pairs, covering the twist, determinant and Landau continuation.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-10 16:14:04.3968234-08:00 | `effective_twist_ipra.zip` | [Uniform margins for auxiliary twists](number-theory/riemann-hypothesis/effective_twist_ipra/README.md) |
| 2026-12-10 16:14:24.9346398-08:00 | `ipra_determinant_audit.zip` | [The selected-cutoff determinant inequality in iPRA](number-theory/riemann-hypothesis/ipra_determinant_audit/README.md) |
| 2026-12-10 16:14:35.5367450-08:00 | `finite_landau_ipra_research.zip` | [Landau continuation on a finite strip grid](number-theory/riemann-hypothesis/finite_landau_ipra_research/README.md) |
| 2026-12-10 16:22:09.3242090-08:00 | `effective_twist_choice.zip` | [Choosing an auxiliary quadratic twist](number-theory/riemann-hypothesis/effective_twist_choice/README.md) |
| 2026-12-10 16:29:06.1273966-08:00 | `determinant_pra_audit.zip` | [Auditing the determinant branch in PRA](number-theory/riemann-hypothesis/determinant_pra/README.md) |
| 2026-12-10 16:40:35.5742275-08:00 | `finite_landau_ipra.zip` | [Landau continuation and parameter dependencies](number-theory/riemann-hypothesis/finite_landau_ipra/README.md) |
| 2026-12-13 20:41:34.1901537-08:00 | `rh_ipra_last_mile.zip` | [A proposed iPRA derivation of ordinary RH](number-theory/riemann-hypothesis/rh_ipra_last_mile/README.md) |
| 2026-12-14 07:36:06.5246861-08:00 | `rh_ipra_frontier.zip` | [Local rank obstructions in the RH proof plan](number-theory/riemann-hypothesis/rh_ipra_frontier/README.md) |

## [Ramsey theory](ramsey-theory/README.md)

### [Arithmetic progressions and sparse Ramsey theory](ramsey-theory/arithmetic-ramsey/README.md)

For colorings, begin with the van der Waerden, Brauer and Rado bounds, then turn to the sparse canonical theorem. For random samples, read sparse Szemerédi before the fixed and adaptive graph comparison. Flexible blocking pairs widen the adaptive range, while the endpoint paper determines a sharp threshold for its particular rule.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:29.1553072-08:00 | `sparse_szemeredi_research` | [Sparse Szemerédi supersaturation and weighted recurrence](ramsey-theory/arithmetic-ramsey/sparse_szemeredi_research/README.md) |
| 2026-12-02 17:38:31.8078445-08:00 | `sparse_canonical_ramsey` | [Canonical progressions in sparse sets and equal-GCD bounds](ramsey-theory/arithmetic-ramsey/sparse_canonical_ramsey/README.md) |
| 2026-12-02 18:17:21.2865799-08:00 | `ramsey_quantifier_gap` | [Fixed and adaptive graphs on sparse arithmetic progressions](ramsey-theory/arithmetic-ramsey/ramsey_quantifier_gap/README.md) |
| 2026-12-02 18:31:38.4784513-08:00 | `adaptive_arithmetic_ramsey` | [Adaptive blocking of progressions in random sets](ramsey-theory/arithmetic-ramsey/adaptive_arithmetic_ramsey/README.md) |
| 2026-12-02 18:31:38.4964414-08:00 | `endpoint_ramsey_threshold` | [The endpoint threshold for arithmetic Ramsey obstructions](ramsey-theory/arithmetic-ramsey/endpoint_ramsey_threshold/README.md) |
| 2026-12-02 20:46:41.2330835-08:00 | `quasipolynomial_ramsey_bounds` | [Quantitative van der Waerden, Brauer and Rado bounds](ramsey-theory/arithmetic-ramsey/quasipolynomial_ramsey_bounds/README.md) |

### [Canonical equal-GCD tuples and sunflower capacity](ramsey-theory/equal-gcd-ramsey/README.md)

Start with the uncolored identity in Study 42. The mixed capacity theorem resolves the exponent gap in the sparse canonical paper and treats the transition to a full avoiding system. Use the joint alphabet theorem for simultaneous small and unrestricted palettes or polynomials over finite fields.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-02 18:31:38.4824412-08:00 | `canonical_gcd_ramsey` | [The equal-GCD exponent with simultaneous colorings](ramsey-theory/equal-gcd-ramsey/canonical_gcd_ramsey_research/README.md) |
| 2026-12-02 18:31:38.4864399-08:00 | `canonical_gcd_ramsey_2026-12-02` | [Canonical equal-GCD thresholds at logarithmic scale](ramsey-theory/equal-gcd-ramsey/canonical_gcd_ramsey_research/README.md) |
| 2026-12-02 18:31:38.4914417-08:00 | `canonical_gcd_ramsey_research` | [Mixed sunflower capacity and canonical equal-GCD thresholds](ramsey-theory/equal-gcd-ramsey/canonical_gcd_ramsey_research/README.md) |

### [Geometric-progression avoidance over finite rings](ramsey-theory/progression-free-polynomials/README.md)

Begin with the obstruction in degree two and its lift by a monic factor. Then follow the extension to finite products and longer progressions.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8572298-08:00 | `finite-ring-density-gap.zip` | [A density gap for progression-free polynomials over finite rings](ramsey-theory/progression-free-polynomials/finite-ring-density-gap/README.md) |

### [Off-diagonal Ramsey numbers and clique constraints](ramsey-theory/graph-ramsey/README.md)

Read the mixed Ramsey paper for the effect of adding one triangle color at a time. The ordered-container transfer treats several larger forbidden cliques. For bounds on local clique neighborhoods or counts of chordal graphs, go directly to the clique budgets paper.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-02 18:17:21.2555097-08:00 | `mixed_ramsey_research` | [Mixed Ramsey numbers with several triangle colors](ramsey-theory/graph-ramsey/mixed_ramsey_research/README.md) |
| 2026-12-02 19:40:17.0034868-08:00 | `flag_ramsey_transfer` | [Ordered containers for mixed multicolor Ramsey numbers](ramsey-theory/graph-ramsey/flag_ramsey_transfer/README.md) |
| 2026-12-02 19:40:17.0445684-08:00 | `ramsey_link_profiles` | [Clique budgets and chordal counts in Ramsey graphs](ramsey-theory/graph-ramsey/ramsey_link_profiles/README.md) |

### [Ramsey multiplicity and Sidorenko inequalities](ramsey-theory/ramsey-multiplicity/README.md)

Begin with the multiplicity exponent, comparing equal and prescribed color proportions. Continue to the triforce for the correction beyond the leading power and its equivalence to a quantitative removal problem. For robust Sidorenko deficits under edge edits, follow the expander paper.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:29.0376769-08:00 | `ramsey-multiplicity` | [Many-color Ramsey multiplicity from the Sidorenko exponent](ramsey-theory/ramsey-multiplicity/ramsey-multiplicity/README.md) |
| 2026-12-02 18:17:21.3187310-08:00 | `triforce_ramsey_research` | [Triforce multiplicity and quantitative simplex removal](ramsey-theory/ramsey-multiplicity/triforce_ramsey_research/README.md) |
| 2026-12-03 12:39:35.9131978-08:00 | `sidorenko_expander_amplification` | [Edit-resilient Sidorenko counterexamples in expanders](ramsey-theory/ramsey-multiplicity/sidorenko_expander_amplification/README.md) |

### [Euclidean and fractal Ramsey theory](ramsey-theory/euclidean/README.md)

#### [Algebraic anchors and Ramsey sets on spheres](ramsey-theory/euclidean/ramsey-anchors/README.md)

Start with quadratic images on the circle, then compare the five-anchor criterion with the four-anchor examples. The finite-core paper extends the analysis to infinite families. Use the three-free-point theorem for higher-dimensional spheres and the elliptic construction for the geometry of the parameter space.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:28.6316795-08:00 | `anchored_spherical_ramsey` | [Three free points on an algebraic sphere](ramsey-theory/euclidean/ramsey-anchors/anchored_spherical_ramsey/README.md) |
| 2026-12-01 21:16:28.9392927-08:00 | `elliptic_ramsey_and_related_results` | [Elliptic curves in Euclidean Ramsey moduli](ramsey-theory/euclidean/ramsey-anchors/elliptic-ramsey/README.md) · [Small primes with prescribed character values and errors](number-theory/number-fields/prime-splitting/prime-signatures/README.md) · [Study 293 · Permanents of rank-one perturbations of symmetric circulants](complexity-theory/counting/permanents/circulant-permanents/README.md) · [Shared material](source-manifests/bundles/elliptic_ramsey_and_related_results/README.md) |
| 2026-12-01 21:16:29.0210916-08:00 | `ramsey-circle` | [Quadratic images and sharp circle thresholds](ramsey-theory/euclidean/ramsey-anchors/ramsey-circle/README.md) |
| 2026-12-02 17:38:31.7868168-08:00 | `ramsey_five_anchor_rigidity` | [Five-anchor rigidity on the circle](ramsey-theory/euclidean/ramsey-anchors/ramsey_five_anchor_rigidity/README.md) |
| 2026-12-02 18:17:21.2727211-08:00 | `ramsey_finite_core` | [Finite cores and maximal Euclidean Ramsey families](ramsey-theory/euclidean/ramsey-anchors/ramsey_finite_core/README.md) |

#### [Ramsey samples of rotations and trigonometric curves](ramsey-theory/euclidean/ramsey-orbits/README.md)

Read the frequency theorem before the first independent-rotation examples. For two phases the interpolation paper gives a test at nineteen points, while the earlier-dated symmetry paper gives the complete criterion. The index set must lack central symmetry, and this suffices. The sharp-threshold paper extends the analysis to more phases.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:29.0645205-08:00 | `ramsey_frequency_threshold` | [Frequency sumsets and trigonometric Ramsey thresholds](ramsey-theory/euclidean/ramsey-orbits/ramsey_frequency_threshold/README.md) |
| 2026-12-02 18:17:21.2391431-08:00 | `independent_rotation_ramsey_2026-12-02` | [Independent rotations and sampling-dependent Ramsey behavior](ramsey-theory/euclidean/ramsey-orbits/independent_rotation_ramsey_2026-12-02/README.md) |
| 2026-12-02 19:40:17.0324854-08:00 | `independent_rotation_ramsey_sharp_thresholds` | [Sharp sampling thresholds for several independent rotations](ramsey-theory/euclidean/ramsey-orbits/independent_rotation_ramsey_sharp_thresholds/README.md) |
| 2026-12-02 19:40:17.0588711-08:00 | `ramsey_orbit_exact_2026-12-02` | [Central symmetry decides the critical two-rotation sample](ramsey-theory/euclidean/ramsey-orbits/ramsey_orbit_exact_2026-12-02/README.md) |
| 2026-12-03 11:59:22.4502611-08:00 | `independent_phase_ramsey_exact_threshold` | [A nineteen-point interpolation test for two independent phases](ramsey-theory/euclidean/ramsey-orbits/independent_phase_ramsey_exact_threshold/README.md) |

#### [Helly numbers and generic Euclidean Ramsey thresholds](ramsey-theory/euclidean/ramsey-thresholds/README.md)

Start with the sharp Helly number (d+1)² and its one-parameter examples. The multiparameter paper gives the full generic thresholds in dimensions two through six. The rotated-simplex construction reaches arbitrarily large dimensions for a specified range of parameters.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-02 17:24:36.6442396-08:00 | `ramsey_helly_research` | [Helly numbers and one-parameter Euclidean Ramsey thresholds](ramsey-theory/euclidean/ramsey-thresholds/ramsey_helly_research/README.md) |
| 2026-12-02 17:38:31.7775932-08:00 | `multiparameter_euclidean_ramsey` | [Generic Euclidean Ramsey thresholds with several parameters](ramsey-theory/euclidean/ramsey-thresholds/multiparameter_euclidean_ramsey/README.md) |
| 2026-12-02 18:31:38.5174429-08:00 | `ramsey_phase_extension` | [Generic Ramsey thresholds in unbounded dimension](ramsey-theory/euclidean/ramsey-thresholds/ramsey_phase_extension/README.md) |

#### [Euclidean Ramsey recognition and derivative tests](ramsey-theory/euclidean/ramsey-recognition/README.md)

For oracle hardness start with the seven-point circle example. For exact coordinates read the higher-order obstruction hierarchy before the uniform jet bound. The required derivative order can grow with dimension, yet a dimension-only bound suffices when the coordinate field has transcendence degree at most one.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-02 09:42:28.3756996-08:00 | `ramsey_recognition_research` | [Study 268 · Information complexity of Euclidean Ramsey recognition](ramsey-theory/euclidean/ramsey-recognition/ramsey_recognition_research/README.md) |
| 2026-12-02 17:24:36.6518124-08:00 | `ramsey_jet_hierarchy` | [Higher-order obstructions to Euclidean Ramsey configurations](ramsey-theory/euclidean/ramsey-recognition/ramsey_jet_hierarchy/README.md) |
| 2026-12-02 18:17:21.3050760-08:00 | `ramsey_uniform_jet_bound` | [Degree-independent jet tests in fixed dimension](ramsey-theory/euclidean/ramsey-recognition/ramsey_uniform_jet_bound/README.md) |

#### [Metric cones and semidefinite constraints in Ramsey theory](ramsey-theory/euclidean/ramsey-metrics/README.md)

Begin with the linear-section theorem and the realization of rational polyhedral cones. The three spectrahedral extensions are parallel constructions. Choose the rational unit-sphere paper for a point bound, the centrally symmetric construction for rank preservation, or the transcendental frame construction to distinguish spherical and Ramsey metrics.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-02 17:38:31.8018489-08:00 | `ramsey_metric_universality` | [Linear sections and polyhedral Ramsey metric cones](ramsey-theory/euclidean/ramsey-metrics/ramsey_metric_universality/README.md) |
| 2026-12-02 18:31:38.5244403-08:00 | `ramsey_spectrahedral_universality` | [Rank-preserving realization of spectrahedral Ramsey cones](ramsey-theory/euclidean/ramsey-metrics/ramsey_spectrahedral_universality/README.md) |
| 2026-12-02 18:31:38.5334402-08:00 | `spectrahedral_ramsey_universality` | [Rational unit-sphere realizations of spectrahedral cones](ramsey-theory/euclidean/ramsey-metrics/spectrahedral_ramsey_universality/README.md) |
| 2026-12-02 19:40:17.0725030-08:00 | `ramsey_spectrahedral` | [Encoding semidefinite constraints by spherical Ramsey metrics](ramsey-theory/euclidean/ramsey-metrics/ramsey_spectrahedral/README.md) |

#### [Fractal distance sets and Ramsey colorings](ramsey-theory/euclidean/fractal-ramsey/README.md)

Choose vertex, pair or distance colorings first. For projections choose the vertex class before the plane. At every sufficiently small scale the translation may vary. A fixed density point works at a set of scales of density one.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-02 17:38:31.7616006-08:00 | `fractal_euclidean_ramsey` | [Fractal distance patterns under vertex and pair colorings](ramsey-theory/euclidean/fractal-ramsey/fractal_euclidean_ramsey/README.md) |
| 2026-12-02 21:18:11.2934965-08:00 | `euclidean_fractal_ramsey` | [Fractal distance sets, projections and canonical progressions](ramsey-theory/euclidean/fractal-ramsey/fractal_euclidean_ramsey/README.md) |

## [Combinatorics and probability](combinatorics-and-probability/README.md)

### [Union-closed families and Frankl’s conjecture](combinatorics-and-probability/union-closed-families/README.md)

The three-omission criterion leads to five-type obstructions and the all-overlap classification. The [three-coordinate entropy estimate](combinatorics-and-probability/union-closed-families/nine-billion/three_coordinate.pdf) extends the strict 39 percent bound through twenty billion sets. For the local lemma approach, read joint laws, lopsided certificates, deletion, deletion-repair and occupancy corrections in that order. Several ZIPs were saved within milliseconds of each other.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-11-25 15:10:19.4521316-08:00 | `union_closed_partial_results.zip` | [Abundant elements outside nearly extremal triples](combinatorics-and-probability/union-closed-families/rare-triples/README.md) · [Point frequencies from structured and random generators](combinatorics-and-probability/union-closed-families/generator-frequencies/README.md) · [Shared material](source-manifests/bundles/union_closed/README.md) |
| 2026-11-25 15:10:43.5050778-08:00 | `union-closed-results.zip` | [Sharp thresholds for overlapping triples](combinatorics-and-probability/union-closed-families/union-closed-results/README.md) |
| 2026-11-25 15:12:54.6521536-08:00 | `union_closed_abundance.zip` | [Prescribed subsets, deletions and translates](combinatorics-and-probability/union-closed-families/union_closed_abundance/README.md) |
| 2026-11-25 15:29:57.1354996-08:00 | `union_closed_refinements_2026-11-25.zip` | [Finite entropy bounds away from chains](combinatorics-and-probability/union-closed-families/union_closed_refinements/README.md) |
| 2026-11-25 15:30:15.4856646-08:00 | `union_closed_entropy_2026_11_25.zip` | [The second entropy extremum](combinatorics-and-probability/union-closed-families/union_closed_entropy_2026_11_25/README.md) |
| 2026-11-25 15:30:36.5701233-08:00 | `union_closed_entropy_research_2026-11-25.zip` | [Entropy of repeated unions](combinatorics-and-probability/union-closed-families/union_closed_entropy/README.md) |
| 2026-11-25 16:06:59.1220008-08:00 | `union-closed-abundance.zip` | [Abundance for linear generator systems](combinatorics-and-probability/union-closed-families/union-closed-abundance/README.md) |
| 2026-11-25 16:06:59.1325468-08:00 | `union_closed_abundance_theorems.zip` | [Unions of projective lines](combinatorics-and-probability/union-closed-families/projective-line-unions/README.md) · [Abundance outside triples and in complete blocks](combinatorics-and-probability/union-closed-families/local-abundance/README.md) · [Shared material](source-manifests/bundles/union_closed_abundance_theorems/README.md) |
| 2026-11-25 16:06:59.1407372-08:00 | `union_closed_frequency_bounds.zip` | [Entropy stability and frequency thresholds](combinatorics-and-probability/union-closed-families/union_closed_frequency_bounds/README.md) |
| 2026-11-25 16:23:16.3928087-08:00 | `union_closed_extensions_2026-11-25(1).zip` | [Near-extremal local patterns and outside elements](combinatorics-and-probability/union-closed-families/union_closed_extensions_local/README.md) |
| 2026-11-25 16:23:16.4038105-08:00 | `union_closed_extensions_2026-11-25.zip` | [Regular generators and iterated union entropy](combinatorics-and-probability/union-closed-families/union_closed_extensions_2026-11-25/README.md) |
| 2026-11-25 16:23:16.4168118-08:00 | `union_closed_joint_laws_2026-11-25.zip` | [Joint laws of distinct unions](combinatorics-and-probability/union-closed-families/union_closed_joint_laws/README.md) |
| 2026-11-25 18:24:48.7749767-08:00 | `union_closed_advances_2026-11-25.zip` | [Ranked frequencies and finite-size bounds](combinatorics-and-probability/union-closed-families/union_closed_advances/README.md) |
| 2026-11-25 18:24:48.7810978-08:00 | `union_closed_cycle_certificates.zip` | [Cycle certificates in oriented graphs](combinatorics-and-probability/union-closed-families/union_closed_cycle_certificates/README.md) |
| 2026-11-25 18:24:48.7864532-08:00 | `union_closed_dense_core_2026-11-25.zip` | [Three omitted generators](combinatorics-and-probability/union-closed-families/union_closed_dense_core_2026-11-25/README.md) |
| 2026-11-25 18:24:48.7914274-08:00 | `union_closed_local_abundance.zip` | [Pointwise abundance at high girth](combinatorics-and-probability/union-closed-families/union_closed_local_abundance/README.md) |
| 2026-11-25 18:24:48.8013673-08:00 | `union_closed_marked_abundance.zip` | [Sharp endpoint frequencies in unions of graph edges](combinatorics-and-probability/union-closed-families/edge-union-frequencies/README.md) · [Deletion costs for low frequencies on the Boolean cube](combinatorics-and-probability/union-closed-families/deletion-costs/README.md) · [Common abundance witnesses for translates](combinatorics-and-probability/union-closed-families/translate-witnesses/README.md) · [Shared material](source-manifests/bundles/marked_abundance/README.md) |
| 2026-11-25 18:24:48.8083886-08:00 | `union_closed_partial_theorems_2026-11-25.zip` | [Degree-four certificates and incidence corrections](combinatorics-and-probability/union-closed-families/union_closed_partial_theorems/README.md) |
| 2026-11-25 18:24:48.8143169-08:00 | `union_closed_rank_transport_2026-11-25.zip` | [Rank transport and the third entropy extremum](combinatorics-and-probability/union-closed-families/union_closed_rank_transport_2026-11-25/README.md) |
| 2026-11-25 18:24:48.8435908-08:00 | `union_closed_structural_theorems.zip` | [Sparse generator incidence graphs](combinatorics-and-probability/union-closed-families/sparse-incidences/README.md) · [Directed cycles and alternating matrix squares](combinatorics-and-probability/union-closed-families/alternating-squares/README.md) · [Abundance from side-exchanging symmetry](combinatorics-and-probability/union-closed-families/side-exchange-symmetry/README.md) · [Circuit surplus for complements of matroid flats](combinatorics-and-probability/union-closed-families/matroid-flats/README.md) · [Shared material](source-manifests/bundles/union_closed_structural_theorems/README.md) |
| 2026-11-25 18:24:48.8489996-08:00 | `union_closed_substitution.zip` | [Substitution of local hypergraphs](combinatorics-and-probability/union-closed-families/union_closed_substitution/README.md) |
| 2026-11-25 18:24:48.8569967-08:00 | `union_closed_three_results.zip` | [A prescribed edge in a union of graph edges](combinatorics-and-probability/union-closed-families/prescribed-edge/README.md) · [Five exceptional generators and a localized witness](combinatorics-and-probability/union-closed-families/private-generators/README.md) · [A 39 percent bound up to nine billion sets](combinatorics-and-probability/union-closed-families/nine-billion/README.md) · [Shared material](source-manifests/bundles/union_closed_three_results/README.md) |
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
| 2026-11-25 19:22:30.9614308-08:00 | `union_closed_sharp_trace_obstructions_2026-11-25.zip` | [Trace obstructions at arbitrary overlap](combinatorics-and-probability/union-closed-families/union_closed_exact_obstruction_theorems_2026-11-25/README.md) |
| 2026-11-25 19:22:30.9670104-08:00 | `union_closed_transversal_bounds.zip` | [Sharp transversal bounds for local abundance](combinatorics-and-probability/union-closed-families/union_closed_transversal/README.md) |
| 2026-11-25 19:22:30.9730334-08:00 | `union_closed_transversal_flow_2026-11-25.zip` | [Complete multipartite transversals](combinatorics-and-probability/union-closed-families/union_closed_transversal_flow_2026-11-25/README.md) |

### [Hamming weights and conditional variance on the Boolean cube](combinatorics-and-probability/boolean-cube/README.md)

Read the Hamming-weight realization theorem first for the fourth- and fifth-order corrections. The all-order paper answers the remaining coefficient question and computes the extra cost of complement symmetry at order six in odd dimensions.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:28.6486641-08:00 | `boolean_cube_variance` | [Hamming weights and conditional variance on the Boolean cube](combinatorics-and-probability/boolean-cube/boolean_cube_variance/README.md) |
| 2026-12-01 21:16:28.8390634-08:00 | `cube_variance_asymptotics_2026-12-01` | [All-order asymptotics of Boolean cube variance](combinatorics-and-probability/boolean-cube/cube_variance_asymptotics_2026-12-01/README.md) |

### [Equitable partitions and singular values of bipartite graphs](combinatorics-and-probability/spectral-design/README.md)

Start with circulants for growing class size and the Frobenius lower bound. For a fixed class size admitting a Hadamard matrix, continue to the construction from disconnected blocks and the special cases of class sizes two and four.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:28.9636659-08:00 | `equitable_spectral_design` | [Equitable spectral designs with prescribed nullspaces](combinatorics-and-probability/spectral-design/equitable_spectral_design/README.md) |

### [Common intersections and stability of subspace arrangements](combinatorics-and-probability/subspace-arrangements/README.md)

Begin with the exact deletion formula for strictly balanced hypergraphs and the examples attaining its coefficient. Then follow the quotient construction to the fractional-partition extension and to lossless compression of finite-field records.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:29.0966490-08:00 | `sharp_common_core_research_2026-11-28` | [Sharp common-core repair of subspace arrangements](combinatorics-and-probability/subspace-arrangements/sharp_common_core_research_2026-11-28/README.md) |

### [Spectra and walks on Cayley graphs](combinatorics-and-probability/cayley-graphs/README.md)

Use the conic argument for the minimum. The second-outdegree study also gives the first two attainable values and labelled counts.

The rank-three minimum has several conic proofs. The second-outdegree paper asks which value comes next and the Cartesian-product paper studies extremal constructions. The two conic_walks ZIP names differ only by a download suffix. Read the seven- and eleven-element field calculations for all ranks. For Hamiltonicity after edge deletions see the prime-generated graphs.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-05 13:17:21.6071837-08:00 | `conic_cayley_research.zip` | [Conic rigidity in oriented Cayley graphs](combinatorics-and-probability/cayley-graphs/conic_cayley/README.md) |
| 2026-12-05 13:17:46.8290544-08:00 | `cayley-outdegrees.zip` | [The first two Cayley graph outdegrees](combinatorics-and-probability/cayley-graphs/conic_walks-second-outdegree/README.md) |
| 2026-12-16 09:18:57.8354867-08:00 | `conic_walks (1).zip` | [The second outdegree of a periodic Cayley walk](combinatorics-and-probability/cayley-graphs/conic_walks-second-outdegree/README.md) |
| 2026-12-16 09:18:57.8374859-08:00 | `conic_walks.zip` | [Cartesian products of extremal conic walks](combinatorics-and-probability/cayley-graphs/conic_walks-cartesian-products/README.md) |
| 2026-12-16 09:18:57.9341497-08:00 | `prime_tours.zip` | [Hamilton cycles in prime-generated Cayley graphs](combinatorics-and-probability/cayley-graphs/prime_tours/README.md) |

### [Combinatorial coefficient calculus](combinatorics-and-probability/coefficient-calculus/README.md)

| Modified (Pacific) | Original source | Study and reading copies |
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

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-12 10:55:43.0091484-08:00 | `ordinal_fibers.zip` | [When ordinal expressions agree](combinatorics-and-probability/ordinal-expressions/ordinal_fibers/README.md) |
| 2026-12-12 11:35:01.5337243-08:00 | `ordinal_cascade.zip` | [A golden-ratio cascade for ordinal powers](combinatorics-and-probability/ordinal-expressions/ordinal_cascade/README.md) |
| 2026-12-12 13:19:35.4531976-08:00 | `ordinal_spectra.zip` | [Gaps and residues in ordinal arithmetic](combinatorics-and-probability/ordinal-expressions/ordinal_spectra/README.md) |
| 2026-12-12 14:03:12.0755476-08:00 | `ordinal_reconstruction.zip` | [Reconstructing ordinal powers from multiplicities](combinatorics-and-probability/ordinal-expressions/ordinal_reconstruction/README.md) |
| 2026-12-12 14:34:45.6115309-08:00 | `ordinal_fluctuations.zip` | [Fluctuations and gaps for ordinal powers](combinatorics-and-probability/ordinal-expressions/ordinal_fluctuations/README.md) |

### [Universal integer and rational sequences](combinatorics-and-probability/universal-sequences/README.md)

For integer sequences, start with the reflection construction. The signed-pattern and polynomial reports consider different transformations. Turn to the last paper for sums and products on the positive rationals.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-11-24 17:00:21.3751037-08:00 | `Novel Theorem Proposal (2).pdf` | [The indestructible enumeration theorem](combinatorics-and-probability/universal-sequences/indestructible_enumeration/README.md) |
| 2026-11-24 17:34:42.0483612-08:00 | `Novel Theorem Proposal (3).pdf` | [The universal arithmetic sequence theorem](combinatorics-and-probability/universal-sequences/universal_arithmetic_sequence/README.md) |
| 2026-11-24 17:36:05.4787459-08:00 | `Polynomial Proof Sequence Theorem.pdf` | [The polynomial-proof sequence theorem](combinatorics-and-probability/universal-sequences/polynomial_proof_sequence/README.md) |
| 2026-11-24 18:22:37.8673005-08:00 | `Universal Integer Sequence Theorem.pdf` | [The universal integer sequence theorem](combinatorics-and-probability/universal-sequences/universal_integer_sequence/README.md) |
| 2026-11-24 18:23:42.3170413-08:00 | `Infinite Reusable Sequence Theorem.pdf` | [The infinitely reusable sequence theorem](combinatorics-and-probability/universal-sequences/reusable_rational_sequence/README.md) |
| 2026-11-24 18:24:49.9531030-08:00 | `Integer Sequence Theorem.pdf` | [The integer sequence that survives arithmetic](combinatorics-and-probability/universal-sequences/integer_sequence_arithmetic/README.md) |

### [Rank and nullity laws over finite fields](combinatorics-and-probability/matrix-rank-laws/README.md)

Begin with rank mixing and compressed observations. Compare the simplex of rank laws after k queries with the Grassmannian examples of hidden bias. In the binary orthogonal model, extreme nullity controls erasures and pair swaps address sampling bias. The symplectic result allows growing radicals.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8753893-08:00 | `grassmann_return_mixing.zip` | [Return probabilities and mixing of finite-field matrix ranks](combinatorics-and-probability/matrix-rank-laws/grassmann_return_mixing/README.md) |
| 2026-12-16 09:18:57.9234069-08:00 | `pair_swap_universality.zip` | [Random pair swaps for uniform self-dual codes](combinatorics-and-probability/matrix-rank-laws/pair_swap_universality/README.md) |
| 2026-12-16 09:18:57.9629971-08:00 | `proveit_threshold_results_2026-11-28.zip` | [Poisson extremes of binary orthogonal submatrix nullities](combinatorics-and-probability/matrix-rank-laws/orthogonal-poisson/README.md) · [Tail thresholds for Fourier sampling at prime logarithms](number-theory/analytic/prime-recovery/prime-sampling/README.md) · [Shared material](source-manifests/bundles/proveit_threshold_results_2026-11-28/README.md) |
| 2026-12-16 09:18:57.9709969-08:00 | `rank_camouflage.zip` | [Rank camouflage on finite Grassmannians](combinatorics-and-probability/matrix-rank-laws/rank_camouflage/README.md) |
| 2026-12-16 09:18:57.9737853-08:00 | `rank_profile_grh_2026-11-28.zip` | [A rank-sensitive Fourier bound for compressed matrix laws](combinatorics-and-probability/matrix-rank-laws/rank_profile_grh_2026-11-28/README.md) |
| 2026-12-16 09:18:57.9757884-08:00 | `rank_query_rigidity.zip` | [Study 311 · Rank ambiguity after adaptive matrix queries](combinatorics-and-probability/matrix-rank-laws/rank_query_rigidity/README.md) |
| 2026-12-16 09:18:58.0398148-08:00 | `symplectic_universality.zip` | [Symplectic compressions with growing radicals](combinatorics-and-probability/matrix-rank-laws/symplectic_universality/README.md) |

### [Schur powers, interpolation and code distance](combinatorics-and-probability/schur-products/README.md)

For rank-one products, compare the bounded-offset law with the coupling at all sample sizes. The two higher_schur_universality archives treat a fixed-degree kernel estimate and a process through unique interpolation. The latter uses the former regime. The Boolean model allows growing degree. For minimum distance, compare the Gilbert–Varshamov and geometric branches, the binary correction and the finite-size transition.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.7911673-08:00 | `boolean_interpolation_and_code_powers.zip` | [Random Boolean interpolation at growing degree](combinatorics-and-probability/schur-products/boolean_interpolation_and_code_powers/README.md) |
| 2026-12-16 09:18:57.8602292-08:00 | `finite_size_code_transitions.zip` | [Finite-size transitions in the minimum distance of code powers](combinatorics-and-probability/schur-products/finite_size_code_transitions/README.md) |
| 2026-12-16 09:18:57.8843890-08:00 | `higher_schur_universality (1).zip` | [A quantitative kernel law for fixed Schur powers](combinatorics-and-probability/schur-products/higher_schur_universality-quantitative/README.md) |
| 2026-12-16 09:18:57.8860476-08:00 | `higher_schur_universality.zip` | [The kernel process for random polynomial interpolation](combinatorics-and-probability/schur-products/higher_schur_universality-kernel-process/README.md) |
| 2026-12-16 09:18:57.9699968-08:00 | `random_schur_powers.zip` | [Minimum distance and critical rank of random Schur powers](combinatorics-and-probability/schur-products/random_schur_powers/README.md) |
| 2026-12-16 09:18:57.9719962-08:00 | `rank_one_code_products.zip` | [Critical rank of random code products at every aspect ratio](combinatorics-and-probability/schur-products/rank_one_code_products/README.md) |
| 2026-12-16 09:18:57.9812719-08:00 | `schur_products_and_powers.zip` | [Rank processes and minimum distance of random Schur products](combinatorics-and-probability/schur-products/schur_products_and_powers/README.md) |

### [Testing dependence in symplectic graph observations](combinatorics-and-probability/symplectic-observations/README.md)

Begin with sparse graphs and the first likelihood correction. On cacti, odd cycles, squares and longer even cycles give different laws. On binary cliques, compare retaining cycle parities with subclique compression, which can lose testing power even when nearly every independent coordinate is retained.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:58.0388156-08:00 | `symplectic_information_and_prime_recovery_2026-11-28.zip` | [Study 312 · Testing symplectic edge observations after linear compression](combinatorics-and-probability/symplectic-observations/cycle-information/README.md) · [Study 313 · Sparse Dirichlet mixtures from nearly linear prime samples](number-theory/analytic/prime-recovery/prime-sparse-recovery/README.md) · [Shared material](source-manifests/bundles/symplectic_information_and_prime_recovery_2026-11-28/README.md) |

### [Spanning by translates and cyclic coverings](combinatorics-and-probability/translate-selection/README.md)

Begin with the moment bounds for a fixed number of translates. Compare cyclic examples with sampling without replacement, then study erasures. The covering result counts shift runs to sharpen the loss in prime cyclic groups.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8763886-08:00 | `grh_optimal_translate_spanning.zip` | [Optimal span of a fixed number of translates](combinatorics-and-probability/translate-selection/grh_optimal_translate_spanning/README.md) |
| 2026-12-16 09:18:57.8793888-08:00 | `grh_spectral_erasure_2026-11-28.zip` | [Erasing translated subspaces under a spectral gap](combinatorics-and-probability/translate-selection/grh_spectral_erasure_2026-11-28/README.md) |
| 2026-12-16 09:18:58.0448156-08:00 | `translate_selection_and_cyclic_coverings.zip` | [Sharp translate selection and cyclic coverings](combinatorics-and-probability/translate-selection/translate_selection/README.md) |

### [Extremal sums of complex Hadamard networks](combinatorics-and-probability/hadamard-networks/README.md)

The forest formula reduces the answer to the smallest disjoint path cover. Continue to the triangle for an example where relabeling a Fourier edge changes the peak.

These papers arrived in mixed sources. Follow the [topic guide](combinatorics-and-probability/hadamard-networks/README.md) or [paper index](source-manifests/bundle-papers.tsv) to their entries.

### [Smith torsion of bipartite cacti](combinatorics-and-probability/cactus-torsion/README.md)

Start with the restriction to abelian 2-groups, then distinguish the 6s construction from the elementary abelian exception. The final examples hide torsion from shallow dyadic observations.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8901679-08:00 | `invariant_derivatives_and_companion_results.zip` | [Smallest bipartite cacti with prescribed Smith torsion](combinatorics-and-probability/cactus-torsion/cactus-smith-torsion/README.md) · [Resolving Dirichlet zeros at exact powers of two](number-theory/analytic/zeta-detection/dyadic-zeros/README.md) · [Exact divisibility of height-two invariant derivatives](number-theory/local-fields/invariant-derivatives/height-two-derivatives/README.md) · [Shared material](source-manifests/bundles/invariant_derivatives_and_companion_results/README.md) |

### [Probability and statistical information](combinatorics-and-probability/probability/README.md)

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-11-22 20:51:14.8037058-08:00 | `one_game_any_table.zip` | [One game, any table of favorites](combinatorics-and-probability/probability/one_game_any_table/README.md) |
| 2026-11-23 12:02:56.8728654-08:00 | `six-move-walk.zip` | [Forecasts for a six-move random walk](combinatorics-and-probability/probability/six-move-walk/README.md) |
| 2026-11-24 08:39:38.2266324-08:00 | `Propose tournament theorem.pdf` | [The programmable tournament paradox](combinatorics-and-probability/probability/programmable_tournament/README.md) |
| 2026-12-02 08:55:18.4942848-08:00 | `exact_degree_statistical_information (1).zip` | [Boolean degree and Fisher information](combinatorics-and-probability/probability/exact_degree_statistical_information/README.md) |
| 2026-12-03 10:51:56.8217113-08:00 | `exact_degree_statistical_information` | [Boolean degree and Fisher information](combinatorics-and-probability/probability/exact_degree_statistical_information/README.md) |

### [Information inequalities and experimental design](combinatorics-and-probability/statistical-information/README.md)

Use the one-bit theorem for a shared hidden channel parameter and the reverse entropy-power theorem for sums of independent log-concave vectors. For convolution experiments, start with the bilateral variance formula before comparing finite signals and cyclic designs.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:36.2118998-08:00 | `binary_convolution_research` | [Binary convolution with arbitrary nuisance coefficients](combinatorics-and-probability/statistical-information/binary_convolution_research/README.md) |
| 2026-12-01 21:16:36.5229597-08:00 | `hidden_common_noise_research` | [One-bit information under hidden common noise](combinatorics-and-probability/statistical-information/hidden_common_noise_research/README.md) |
| 2026-12-01 21:16:36.9630646-08:00 | `sharp_reverse_entropy_research_2026-12-01` | [Reverse entropy power for finitely many log-concave summands](combinatorics-and-probability/statistical-information/sharp_reverse_entropy_research_2026-12-01/README.md) |

### [Integer mixtures and causal discovery](combinatorics-and-probability/integer-unmixing/README.md)

Begin with the integer causal recovery paper for exact recognition by Schur complements. The Gaussian recovery paper sharpens the sample rate and stability radius. The robust extension uses its clean-sample converse and treats adaptive replacements.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-02 10:52:27.1857173-08:00 | `integer_gaussian_recovery_2026-12-01` | [Study 271 · Optimal samples for integer Gaussian source recovery](combinatorics-and-probability/integer-unmixing/integer_gaussian_recovery_2026-12-01/README.md) |
| 2026-12-03 12:50:20.1818236-08:00 | `robust_integer_unmixing_2026-12-03` | [Study 272 · Robust integer unmixing under sample contamination](combinatorics-and-probability/integer-unmixing/robust_integer_unmixing_2026-12-03/README.md) |

### [Gaussian partitions and noise stability](combinatorics-and-probability/gaussian-partitions/README.md)

The trace-envelope paper gives a dimension-free bound, explicit planar realizations and an optimized cubic asymptotic for symmetric sectors at critical noise.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-02 17:38:31.8669880-08:00 | `anisotropic_gaussian_propeller` | [Anisotropic Gaussian propellers and feasible moment spectra](combinatorics-and-probability/gaussian-partitions/anisotropic_propeller_research/README.md) |
| 2026-12-02 17:38:31.8780698-08:00 | `anisotropic_propeller_research` | [Gaussian partition thresholds and the trace envelope](combinatorics-and-probability/gaussian-partitions/anisotropic_propeller_research/README.md) |

### [Broadcasting and reconstruction on trees](combinatorics-and-probability/tree-reconstruction/README.md)

Use sparse reconstruction to choose observation sites. On regular trees, read the finite-depth Gaussian law before the weak-disorder Gamma limit. The observation-budget paper combines both limits to optimize repetitions after learning the environment.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:36.4455369-08:00 | `four_state_critical_scaling_2026-11-30` | [Critical scaling for four-state broadcasts on regular trees](combinatorics-and-probability/tree-reconstruction/four_state_critical_scaling_2026-11-30/README.md) |
| 2026-12-01 21:16:36.8228847-08:00 | `reconstruction_and_bath_research_2026-12-01` | [Gamma limits in disordered tree reconstruction](combinatorics-and-probability/tree-reconstruction/disordered-tree-limits/README.md) · [Classical capacity through correlated thermal qubit baths](physics/quantum-information/correlated-baths/README.md) · [Shared material](source-manifests/bundles/reconstruction_and_bath_research_2026-12-01/README.md) |
| 2026-12-01 21:16:37.0012611-08:00 | `sparse_reconstruction_2026-11-30` | [Sparse terminal observations on noisy trees](combinatorics-and-probability/tree-reconstruction/sparse_reconstruction_2026-11-30/README.md) |

### [Ising models and sampling barriers](combinatorics-and-probability/spin-systems/README.md)

For Ising models, compare the tree coding obstruction with the planar ground-state argument in Section 2 of the six-consequence paper. For slow mixing, read the uniform graphon deficit estimate before the replica-exchange lower bound.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:36.2646266-08:00 | `bipartite_tempering_research` | [Study 295 · Entropy barriers and slow mixing under graph-pattern penalties](combinatorics-and-probability/spin-systems/bipartite_tempering_research/README.md) |
| 2026-12-01 21:16:36.6166404-08:00 | `ising_locality_and_smooth_volume_2026-11-30` | [Local coding at the tree Ising threshold](combinatorics-and-probability/spin-systems/critical-ising-locality/README.md) · [Study 299 · Exact volume arbitrarily close to a Euclidean ball](complexity-theory/hardness-and-inference/inference-hardness/smooth-volume-hardness/README.md) · [Shared material](source-manifests/bundles/ising_locality_and_smooth_volume_2026-11-30/README.md) |
| 2026-12-01 21:49:11.0071323-08:00 | `crossfield_consequences_2026-12-01` | [Six conditional transfers from Ising ground states to operator algebras](combinatorics-and-probability/spin-systems/crossfield_consequences_2026-12-01/README.md) |

### [Random sets, spectral samples and matrix rank](combinatorics-and-probability/random-structures/README.md)

For stick sums, distinguish independent environments in the intersection theorem from two draws in one environment in the collision theorem. For graph resampling, see the hypergraph-noise paper under the Boolean cube. For a symmetric random matrix with additional rows, start with the separate rank-deficiency paper.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:36.3665453-08:00 | `critical_stick_intersections` | [Critical intersections of random stick sums](combinatorics-and-probability/random-structures/critical_stick_intersections/README.md) |
| 2026-12-01 21:16:36.7185400-08:00 | `proveit_memory_and_intermittency_2026-12-01` | [Saturation of random stick-breaking collision moments](combinatorics-and-probability/random-structures/stick-breaking-intermittency/README.md) · [Noise scales of minimally sensitive hypergraph properties](combinatorics-and-probability/boolean-cube/hypergraph-noise/README.md) · [Shared material](source-manifests/bundles/proveit_memory_and_intermittency_2026-12-01/README.md) |
| 2026-12-03 12:39:35.9289086-08:00 | `sharp_random_rank_laws` | [Rank deficiency after independent random observations](combinatorics-and-probability/random-structures/sharp_random_rank_laws/README.md) |

## [Geometry and topology](geometry/README.md)

### [Minimum-volume enclosing tetrahedra](geometry/tetrahedra/README.md)

The 69 dated sources lead to 60 papers. T01–T58 study tetrahedra in three dimensions. T59 and T60 share one paper on enclosing 4-simplices. The two entries distinguish the twenty-gap argument from the five-section bounds and exact product laws. T61 extends these methods to five dimensions and uses twenty triple directions to exploit an inscribed reflection. The [successor map](geometry/tetrahedra/README.md#review-and-successor-map) explains the eight redirected sources. The December 15 *Four sections* strengthens the December 12 computation from 1800/341 to 540/103. T56–T58 build on the December 15 calculation. T58 adds a separate estimate for nearly isotropic shapes. See the [overview](geometry/tetrahedra/tetrahedra-overview.pdf) for the parallel lines of research.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-10 14:18:17.0642747-08:00 | `tetrahedral_enclosure.zip` | [The universal enclosure problem and the cube conjecture](geometry/tetrahedra/tetrahedral_enclosure/README.md) |
| 2026-12-10 14:18:51.4861287-08:00 | `circumscribed_tetrahedron.zip` | [Minimum-volume circumscribed tetrahedra](geometry/tetrahedra/circumscribed_tetrahedron/README.md) |
| 2026-12-10 14:48:07.6258710-08:00 | `tetrahedral_enclosure_improved.zip` | Quantitative facet contact and opposite simplices → [T09 · Averaging near-minimal star contacts](geometry/tetrahedra/tetrahedral_star_contacts/README.md) |
| 2026-12-10 14:52:48.1472593-08:00 | `tetrahedral_bound_improvement.zip` | [An explicit improvement below nine](geometry/tetrahedra/tetrahedral_bound_improvement/README.md) |
| 2026-12-10 15:11:52.2855842-08:00 | `tetrahedral_directional_bound.zip` | [Directional stability from three facet tilts](geometry/tetrahedra/tetrahedral_directional_bound/README.md) |
| 2026-12-10 15:18:59.2609710-08:00 | `tilted_star_enclosure.zip` | Tilted star tetrahedra and support inequalities → [T10 · Localization on the normal skeleton](geometry/tetrahedra/tetrahedral_normal_skeleton/README.md) |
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
| 2026-12-11 10:38:24.5444046-08:00 | `tetrahedral_tilted_support.zip` | Tilted product supports and effective excursions → [T27 · Joint tilted-support inequalities](geometry/tetrahedra/tetrahedral_tilted_variance/README.md) |
| 2026-12-11 11:19:16.9295334-08:00 | `tetrahedral_local_envelopes.zip` | Local envelopes for tilted products → [T31 · Supporting depths and tilted products](geometry/tetrahedra/tetrahedral_depth_caps/README.md) |
| 2026-12-11 11:19:25.4458615-08:00 | `tetrahedral_tilted_variance.zip` | [Joint tilted-support inequalities](geometry/tetrahedra/tetrahedral_tilted_variance/README.md) |
| 2026-12-11 11:19:52.1579049-08:00 | `tetrahedral_tilted_variance(1).zip` | [Weighted tilted variance](geometry/tetrahedra/tetrahedral_tilted_variance_weighted/README.md) |
| 2026-12-11 11:49:11.6469505-08:00 | `tetrahedral_asymmetric_contacts.zip` | [Asymmetric tilted contacts](geometry/tetrahedra/tetrahedral_asymmetric_contacts/README.md) |
| 2026-12-11 11:49:50.3102380-08:00 | `tetrahedral_sharp_supports.zip` | [Quartic certificates for contact supports](geometry/tetrahedra/tetrahedral_sharp_supports/README.md) |
| 2026-12-11 11:53:06.6921855-08:00 | `tetrahedral_depth_caps.zip` | [Supporting depths and tilted products](geometry/tetrahedra/tetrahedral_depth_caps/README.md) |
| 2026-12-11 12:12:02.7872237-08:00 | `tetrahedral_convex_certificates.zip` | Enriched convex contact certificates → [T33 · Cubic contact amplification](geometry/tetrahedra/tetrahedral_cubic_amplification/README.md) |
| 2026-12-11 12:21:55.8295960-08:00 | `tetrahedral_coupled_depths.zip` | [Coupling the depth caps](geometry/tetrahedra/tetrahedral_coupled_depths/README.md) |
| 2026-12-11 12:31:05.9167106-08:00 | `tetrahedral_depth_profiles.zip` | Joint profiles of supporting depths → [T33 · Cubic contact amplification](geometry/tetrahedra/tetrahedral_cubic_amplification/README.md) |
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
| 2026-12-12 11:15:15.8467805-08:00 | `tetrahedral_signed_projections.zip` | Signed endpoint displacements → [T51 · Adaptive tilts and exposed faces](geometry/tetrahedra/tetrahedral_adaptive_tilts/README.md) |
| 2026-12-12 12:01:30.6423296-08:00 | `tetrahedral_adaptive_tilts.zip` | [Adaptive tilts and exposed faces](geometry/tetrahedra/tetrahedral_adaptive_tilts/README.md) |
| 2026-12-12 12:02:01.5332555-08:00 | `tetrahedral_profiles.zip` | [Facet-centroid profiles and limits of star tests](geometry/tetrahedra/tetrahedral_profiles/README.md) |
| 2026-12-12 12:45:04.3916057-08:00 | `tetrahedral_cycles.zip` | [Cycles of supporting planes](geometry/tetrahedra/tetrahedral_cycles/README.md) |
| 2026-12-12 15:04:46.7847111-08:00 | `tetrahedral_cuts.zip` | [Directed cuts and tetrahedral contact heights](geometry/tetrahedra/tetrahedral_cuts/README.md) |
| 2026-12-12 16:11:14.4791513-08:00 | `tetrahedral_four_sections.zip` | Four sections of a convex body, December 12 → [T55 · Four sections of a convex body, December 15](geometry/tetrahedra/tetrahedral_four_sections_2026-12-15/README.md) |
| 2026-12-15 12:35:13.7760006-08:00 | `tetrahedral_four_sections (1).zip` | [Four sections of a convex body, December 15](geometry/tetrahedra/tetrahedral_four_sections_2026-12-15/README.md) |
| 2026-12-15 13:30:38.9131809-08:00 | `tetrahedral_margins.zip` | [Tighter margins for tetrahedral enclosure](geometry/tetrahedra/tetrahedral_margins/README.md) |
| 2026-12-15 18:04:17.8998525-08:00 | `tetrahedral_cyclic_cones.zip` | [Cyclic edge cones for tetrahedral enclosure](geometry/tetrahedra/tetrahedral_cyclic_cones/README.md) |
| 2026-12-16 20:04:50.2403192-08:00 | `tetrahedral_john_duality.zip` | [T58 · Section-John duality and coupled curvature](geometry/tetrahedra/tetrahedral_john_duality/README.md) |
| 2026-12-17 11:07:59.8937100-08:00 | `enclosing_simplices_R4.zip` | [T59 · Four dimensions, twenty gaps](geometry/tetrahedra/enclosing_simplices_R4/README.md) |
| 2026-12-17 14:16:12.7687948-08:00 | `enclosing_simplices_R4_improved.zip` | [T60 · Five sections, prisms and cones](geometry/tetrahedra/enclosing_simplices_R4/README.md) |
| 2026-12-17 17:56:21.0820148-08:00 | `enclosing_simplices_R5.zip` | [T61 · Enclosing 5-simplices, six sections and an inscribed reflection](geometry/tetrahedra/enclosing_simplices_R5/README.md) |

### [Shortest paths and rigid motion](geometry/convex-bodies/README.md)

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-11-25 13:08:49.6379201-08:00 | `computable_globe_2026-11-25.zip` | [Computable globes and noncomputable shortest paths](geometry/convex-bodies/computable_globe/README.md) |
| 2026-11-25 13:11:19.2673965-08:00 | `motionless_fit_2026-11-25.zip` | [Many fitting orientations without continuous motion](geometry/convex-bodies/motionless_fit/README.md) |

### [Convex duality, entropy and Minkowski stability](geometry/convex-duality/README.md)

Use the Legendre duality argument for functional inequalities and lattice applications under the stated Mahler and slicing hypotheses. For stability, begin with the logarithmic oscillation bound under the even logarithmic Brunn–Minkowski hypothesis, then examine the nearly circular examples showing sharpness.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:30.0484555-08:00 | `renewal_and_convexity_2026-12-01` | [Sharp stability for the even Minkowski problem](geometry/convex-duality/convex-inverse-stability/README.md) · [A shared renewal clock for overlapping random series](combinatorics-and-probability/random-structures/renewal-small-balls/README.md) · [Shared material](source-manifests/bundles/renewal_and_convexity_2026-12-01/README.md) |
| 2026-12-02 20:04:44.4849935-08:00 | `mahler_entropy_duality` | [Functional Mahler inequalities and dual log-concave entropy](geometry/convex-duality/mahler_entropy_duality/README.md) |

### [Ellipsoid enclosure of curves and surfaces](geometry/ellipsoid-enclosure/README.md)

Start with the harmonic ellipsoid and its inverse-linear semiaxes. Next read the continuously differentiable square construction and the finite-dimensional bound for Lipschitz images. The independent packing article asks which uncovered sets one family of squares can leave.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:29.3749366-08:00 | `proveit_flat_square_and_companion_theorems` | [A harmonic ellipsoid for every rectifiable curve](geometry/ellipsoid-enclosure/harmonic-ellipsoid/README.md) · [A flat square escaping every Hilbert–Schmidt ellipsoid](geometry/ellipsoid-enclosure/flat-square-escape/README.md) · [Universal accumulation sets for square packings](geometry/discrete-geometry/universal-square-packings/README.md) · [Shared material](source-manifests/bundles/proveit_flat_square_and_companion_theorems/README.md) |

### [Isoperimetric phase transitions on the cubic torus](geometry/torus-isoperimetry/README.md)

For several nested regions, begin with the common choice of shape near a transition and the resulting perimeter penalty. For a single region with repulsion, follow the two coexistence curves to see why the volume range favoring tubes contracts.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:30.2209790-08:00 | `torus_nesting_research` | [Nested isoperimetric regions on the cubic torus](geometry/torus-isoperimetry/torus_nesting_research/README.md) |
| 2026-12-01 21:16:30.3393736-08:00 | `weak_repulsion_torus_2026-11-30` | [Weak Coulomb repulsion and the tube phase](geometry/torus-isoperimetry/weak_repulsion_torus_2026-11-30/README.md) |

### [Chow groups and abelian varieties over finite fields](geometry/algebraic-cycles/README.md)

Start with motives of abelian type to see how rational and numerical equivalence are related. Continue to Frobenius eigenvalue relations for bounds on generation codimension and descent periods. The independent matrix-current and tensor-extraction papers have their own guides under physics and tensors.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:28.3152246-08:00 | `abelian_type_chow_finite_fields` | [Chow motives of abelian type over finite fields](geometry/algebraic-cycles/abelian_type_chow_finite_fields/README.md) |
| 2026-12-01 21:16:28.5538966-08:00 | `proveit_research_2026-12-01` | [Generating Chow rings of all powers of an abelian variety](geometry/algebraic-cycles/chow-generation/README.md) · [Matrix currents and a Fermi-sea transition](physics/fermionic-currents/matrix-current-continuum/README.md) · [Study 286 · Critical faces in finite-copy tensor extraction](complexity-theory/tensors/graph-tensors/critical-tensor-faces/README.md) · [Shared material](source-manifests/bundles/proveit_research_2026-12-01/README.md) |

### [Dissections and color patterns](geometry/discrete-geometry/README.md)

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-11-23 09:16:51.6160780-08:00 | `universal_bullseye_theorem_package.zip` | [The universal bullseye coloring](geometry/discrete-geometry/universal_bullseye/README.md) |
| 2026-12-03 20:31:28.3056624-08:00 | `oeis_a049021_paper_and_code.zip` | [Rectangular dissections and OEIS A049021](geometry/discrete-geometry/oeis_a049021_paper_and_code/README.md) |

### [X-ray tomography of knots and links](geometry/tomography/README.md)

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-11-24 22:00:29.1759557-08:00 | `Novel theorem proposal (4).pdf` | [The indistinguishable knots theorem](geometry/tomography/Prescribed_Xray_Directions/README.md) |
| 2026-11-25 13:06:08.2002918-08:00 | `Prescribed_Xray_Directions.zip` | [Wires with prescribed X-ray directions](geometry/tomography/Prescribed_Xray_Directions/README.md) |
| 2026-11-25 13:07:27.3700393-08:00 | `indistinguishable_wires.zip` | [Knots with indistinguishable X-rays](geometry/tomography/indistinguishable_wires/README.md) |

### [Maps, paths and planar dust](geometry/maps-and-paths/README.md)

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-11-23 08:34:02.2242475-08:00 | `A globe can be flattened with no distortion at almost every point.pdf` | [A globe can be flattened with no distortion at almost every point](geometry/maps-and-paths/globe_flattening/README.md) |
| 2026-11-24 08:44:17.7974388-08:00 | `Propose Dust Theorem.pdf` | [The infinite-steering dust theorem](geometry/maps-and-paths/infinite_steering_dust/README.md) |
| 2026-11-24 08:58:29.8115710-08:00 | `Circular Bowl Theorem.pdf` | [The Circular Bowl Paradox](geometry/maps-and-paths/circular_bowl/README.md) |
| 2026-11-25 13:24:35.3979656-08:00 | `Novel counterintuitive geometric theorem - Claude.pdf` | [Two planar dusts and their obstructions to motion](geometry/maps-and-paths/planar_dust/README.md) |

### [Projection dimensions of self-similar measures](geometry/fractal-projections/README.md)

Start with the linear relations that partition the space of directions. Then examine the exceptional subspheres and the application to convolutions of Cantor measures.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:37.1252132-08:00 | `projection_dimension_research` | [Projection dimension spectra and Cantor convolutions](geometry/fractal-projections/projection_dimension_research/README.md) |

### [Ehrhart numerators and fractional matchings](geometry/lattice-polytopes/README.md)

Read the simplex-dilate formula first and then specialize to graph polytopes to obtain the matching criterion.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8723891-08:00 | `fractional_matchings.zip` | [Fractional perfect matchings and Ehrhart numerators](geometry/lattice-polytopes/fractional_matchings/README.md) |

### [Integral Gram determinant minima](geometry/gram-extrema/README.md)

The algebraic limit paper reduces every interior density to finitely many directions on compact intervals. For densities from 5/36 up to one half, the sharp phase formulas evaluate the minimum explicitly and locate the change of slope at one sixth.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8878940-08:00 | `integral_gram_phases_2026-11-28.zip` | [Sharp phases of the integral Gram determinant](geometry/gram-extrema/integral_gram_phases/README.md) |
| 2026-12-16 09:18:57.9381496-08:00 | `proveit_algebraic_limits_and_sparse_repair.zip` | [Algebraic limits of integral Gram determinants](geometry/gram-extrema/gram-limits/README.md) · [Study 310 · Recovering polynomials by sparse rescaling under symmetric noise](complexity-theory/computation-and-information/query-complexity/sparse-rescaling/README.md) · [Shared material](source-manifests/bundles/proveit_algebraic_limits_and_sparse_repair/README.md) |

## [Analysis and special functions](analysis/README.md)

### [Zero-free intervals of trigonometric polynomials](analysis/power-frequency-gaps/README.md)

For square frequencies, the general power bound gives an upper estimate of about 0.238826. The [positive-filter paper](analysis/positive-filters/positive_filters/README.md) proves existence of the limit C₂ and gives C₂ < 0.236798230916. The [rational covering certificate](analysis/power-frequency-gaps/power_gap_extension/README.md) gives 0.23621. For the tightest interval in this collection, see the [asymmetry paper](analysis/positive-filters/spectral_asymmetry/README.md), which reports **0.23345675 < C₂ < 0.235687**. Its Fourier-weighted argument improves the lower bound √3 − 3/2. The exact value remains open.

For arithmetic progressions begin just above step ratio two, then use the fractional-power expansion at every positive even resonance. The wide-step minimax formula treats all phases uniformly when the ratio grows and the number of frequencies is fixed.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:55.4685729-08:00 | `power_frequency_gaps_2026-12-02` | [Zero-free intervals for power frequencies](analysis/power-frequency-gaps/power_frequency_gaps_2026-12-02/README.md) |
| 2026-12-03 10:51:55.4970982-08:00 | `power_gap_extension` | [Rational covering certificates for square frequencies](analysis/power-frequency-gaps/power_gap_extension/README.md) |
| 2026-12-16 09:18:57.8901679-08:00 | `kozma_oravecz_even_resonances_2026-11-28.zip` | [Zero-free gaps near all even resonances](analysis/power-frequency-gaps/kozma_oravecz_even_resonances_2026-11-28/README.md) |
| 2026-12-16 09:18:57.8911745-08:00 | `kozma_oravecz_resonance_2026-11-28.zip` | [The zero-free gap just above resonance two](analysis/power-frequency-gaps/kozma_oravecz_even_resonances_2026-11-28/README.md) |
| 2026-12-16 09:18:57.9639969-08:00 | `proveit_wide_progression_minimax_2026-11-29.zip` | [A minimax law for wide zero-free progressions](analysis/power-frequency-gaps/proveit_wide_progression_minimax_2026-11-29/README.md) |

### [Positive filters with prescribed transform zeros](analysis/positive-filters/README.md)

Begin with the strip inequality and the arithmetic band asymptotic. The asymmetry paper uses a retained Fourier coefficient to bound the excess width. For two frequencies compare the convergence rates under their stated hypotheses. The dyadic paper treats a missing odd channel.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8477612-08:00 | `dyadic_filter_deletion_research.zip` | [Deleting one odd channel from a dyadic filter](analysis/positive-filters/dyadic_filter_deletion_research/README.md) |
| 2026-12-16 09:18:57.9261410-08:00 | `positive_filters.zip` | [Degree and discriminant from optimal zeta-zero filters](analysis/positive-filters/positive_filters/README.md) |
| 2026-12-16 09:18:57.9546606-08:00 | `proveit_quantitative_width_law_2026-11-29.zip` | [Rates for two-frequency zero-filter widths](analysis/positive-filters/proveit_quantitative_width_law_2026-11-29/README.md) |
| 2026-12-16 09:18:58.0358144-08:00 | `spectral_asymmetry.zip` | [The width penalty for asymmetric positive zero filters](analysis/positive-filters/spectral_asymmetry/README.md) |

### [Fourier zeros and minimal support radii](analysis/fourier-support/README.md)

Start with directional bounds and the full one-dimensional deficit profile. Move from signed pairs and coordinate differences to doubled axes, then higher harmonics and the sharp lattice correction. For uniform marginals read all coordinate harmonics before the disk and dimension 14 result, then mixed harmonics. The torus hardness theorem treats arbitrary instances in growing dimension.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.9391500-08:00 | `proveit_fourier_all_axis_harmonics_2026-11-30.zip` | [Fourier support with all coordinate harmonics](analysis/fourier-support/proveit_fourier_all_axis_harmonics_2026-11-30/README.md) |
| 2026-12-16 09:18:57.9391500-08:00 | `proveit_fourier_bc_radius_2026-11-30.zip` | [A period-three correction for the type BC Fourier radius](analysis/fourier-support/proveit_fourier_bc_radius_2026-11-30/README.md) |
| 2026-12-16 09:18:57.9401491-08:00 | `proveit_fourier_disk_and_rank14_2026-12-01.zip` | [Fourier support in a disk and an obstruction in dimension 14](analysis/fourier-support/proveit_fourier_disk_and_rank14_2026-12-01/README.md) |
| 2026-12-16 09:18:57.9411495-08:00 | `proveit_fourier_higher_harmonics_2026-11-30.zip` | [Higher coordinate harmonics and Fourier support radii](analysis/fourier-support/proveit_fourier_higher_harmonics_2026-11-30/README.md) |
| 2026-12-16 09:18:57.9421501-08:00 | `proveit_fourier_mixed_harmonics_2026-12-01.zip` | [Mixed harmonics and constant-energy Fourier support](analysis/fourier-support/proveit_fourier_mixed_harmonics_2026-12-01/README.md) |
| 2026-12-16 09:18:57.9421501-08:00 | `proveit_fourier_root_radii_2026-11-30.zip` | [Fourier support for coordinate differences and doubled axes](analysis/fourier-support/proveit_fourier_root_radii_2026-11-30/README.md) |
| 2026-12-16 09:18:57.9431505-08:00 | `proveit_fourier_sharp_lattice_correction_2026-11-30.zip` | [The sharp lattice correction for higher harmonics](analysis/fourier-support/proveit_fourier_sharp_lattice_correction_2026-11-30/README.md) |
| 2026-12-16 09:18:57.9589969-08:00 | `proveit_signed_pair_radius_2026-11-30.zip` | [Exact Fourier support radii for signed pairs](analysis/fourier-support/proveit_signed_pair_radius_2026-11-30/README.md) |
| 2026-12-16 09:18:57.9599968-08:00 | `proveit_support_finite_deficit_2026-11-29.zip` | [The exact transport profile for a Fourier-zero deficit](analysis/fourier-support/proveit_support_finite_deficit_2026-11-29/README.md) |
| 2026-12-16 09:18:57.9609972-08:00 | `proveit_support_uncertainty_2026-11-29.zip` | [Transport stability and directional Fourier support bounds](analysis/fourier-support/proveit_support_uncertainty_2026-11-29/README.md) |

### [Spectral endpoints from sparse moments](analysis/spectral-moments/README.md)

Read the multiplicity criterion and root-splitting argument before the exact degree-three calculation. Apply the large-stride criterion to the distances of the first positive zeta zeros.

These papers arrived in mixed sources. Follow the [topic guide](analysis/spectral-moments/README.md) or [paper index](source-manifests/bundle-papers.tsv) to their entries.

### [Laplace cancellation on short windows](analysis/cutoff-windows/README.md)

Begin with inverse powers and logarithmic windows. The simultaneous theorem gives optimal finite sample counts, and the stretched-exponential theorem replaces log T by T^θ for accuracy exp(−T^θ).

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8385033-08:00 | `cutoff_frontier_2026-11-28.zip` | [Cancellation windows at stretched-exponential accuracy](analysis/cutoff-windows/cutoff_frontier/README.md) |
| 2026-12-16 09:18:57.8773901-08:00 | `grh_sharp_logarithmic_cutoff.zip` | [Sharp logarithmic windows for local Laplace cancellation](analysis/cutoff-windows/logarithmic_cutoff/README.md) |
| 2026-12-16 09:18:57.8961719-08:00 | `logarithmic_window_cancellation_2026-11-28.zip` | [Simultaneous cancellation with finitely many samples](analysis/cutoff-windows/logarithmic_window_cancellation/README.md) |

### [Certified sampling of the Barnes G derivative](analysis/barnes-sampling/README.md)

The dyadic method groups 2²⁶−1 rows into 26 polynomial blocks. The midpoint method reaches 128 absolute bits with 20 direct rows and 22 correction terms.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.7878140-08:00 | `barnes-cubic-dyadic.zip` | [Dyadic sampling of the Barnes cubic series](analysis/barnes-sampling/barnes-cubic-dyadic/README.md) |
| 2026-12-16 09:18:57.7891629-08:00 | `barnes-midpoint-sampler.zip` | [Midpoint certificates for the Barnes G derivative](analysis/barnes-sampling/barnes-midpoint-sampler/README.md) |

### [Fabius and Rvachev functions](analysis/fabius-rvachev/README.md)

The inversion paper uses the asymptotic expansion at zero. For the Fourier work, the lobe paper builds on the peaks paper and both studies of valleys.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:37.1032730-08:00 | `fabius-derivatives` | [Three universal Fabius derivatives and an obstruction at four](analysis/fabius-rvachev/fabius-derivatives/README.md) |
| 2026-12-13 19:07:56.8858442-08:00 | `fabius_asymptotics.zip` | [Fabius asymptotics at zero](analysis/fabius-rvachev/fabius_asymptotics/README.md) |
| 2026-12-13 20:33:42.5738705-08:00 | `fabius_exact.zip` | [Exact Fabius values and q-analogs](analysis/fabius-rvachev/fabius_exact/README.md) |
| 2026-12-14 08:35:14.9843378-08:00 | `fabius_inverse.zip` | [Inverting the Fabius function near zero](analysis/fabius-rvachev/fabius_inverse/README.md) |
| 2026-12-14 09:43:51.7209244-08:00 | `up_fourier_frontiers.zip` | [Rare Fourier valleys of Rvachev functions](analysis/fabius-rvachev/up_fourier_frontiers/README.md) |
| 2026-12-14 09:50:20.5151323-08:00 | `rvachev_peaks.zip` | [Fourier peaks on dyadic annuli](analysis/fabius-rvachev/rvachev_peaks/README.md) |
| 2026-12-14 10:03:49.6836301-08:00 | `fabius_fourier_frontiers.zip` | [Fourier valleys of the Fabius–Rvachev function](analysis/fabius-rvachev/fabius_fourier_frontiers/README.md) |
| 2026-12-14 11:31:33.5019559-08:00 | `rvachev_lobes.zip` | [Fourier lobes of the Rvachev up-function](analysis/fabius-rvachev/rvachev_lobes/README.md) |

### [Lerch zeros and polylogarithms](analysis/lerch-polylogarithms/README.md)

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-14 15:07:23.4105120-08:00 | `lerch_zeros.zip` | [Exceptional zeros of the Lerch transcendent](analysis/lerch-polylogarithms/lerch_zeros/README.md) |
| 2026-12-14 18:11:10.8828877-08:00 | `polylogarithm_identities.zip` | [Gaussian harmonic sums and the exact Tate denominator](analysis/lerch-polylogarithms/gaussian-harmonic-sums/README.md) · [The angular zero arc of a double polylogarithm](analysis/lerch-polylogarithms/angular-zero-arc/README.md) · [The rational Herglotz integral](analysis/lerch-polylogarithms/rational-herglotz/README.md) · [Shared material](source-manifests/bundles/polylogarithm_identities/README.md) |
| 2026-12-14 20:03:56.9666905-08:00 | `lerch_spectrum.zip` | [Asymptotics of Lerch zero collisions](analysis/lerch-polylogarithms/lerch_spectrum/README.md) |

### [q-series, q-products and partitions](analysis/q-series/README.md)

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-14 10:27:09.1952130-08:00 | `Gaussian_Coefficient_Calculus_II.zip` | [Gaussian coefficient calculus, volume II](analysis/q-series/Gaussian_Coefficient_Calculus_II/README.md) |
| 2026-12-14 11:33:34.9408726-08:00 | `inverse_q_products.zip` | [Inverse branches of q-products](analysis/q-series/inverse_q_products/README.md) |
| 2026-12-14 12:24:08.5563618-08:00 | `theta_minors.zip` | [Minors of the Andrews–Gordon products](analysis/q-series/theta_minors/README.md) |
| 2026-12-14 12:51:57.3474834-08:00 | `inverse_q_analogs_frontiers.zip` | [Inverting q-products and Gaussian coefficients](analysis/q-series/inverse_q_analogs_frontiers/README.md) |
| 2026-12-14 12:54:12.9497855-08:00 | `boundary_limits.zip` | [Boundary limits of basic hypergeometric series](analysis/q-series/boundary_limits/README.md) |
| 2026-12-14 13:43:49.0012847-08:00 | `theta_bailey_partition_frontiers.zip` | [Theta products, Bailey kernels, and partition identities](analysis/q-series/theta_bailey_partition_frontiers/README.md) |
| 2026-12-14 14:01:44.0650583-08:00 | `basic_hypergeometric_qgamma_frontiers.zip` | [The q-gamma minimum and hypergeometric summation](analysis/q-series/basic_hypergeometric_qgamma_frontiers/README.md) |

### [Infinite series and universal sampling](analysis/series-and-sampling/README.md)

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-11-24 17:32:12.8873565-08:00 | `Novel theorem request.pdf` | [The programmable shuffle theorem](analysis/series-and-sampling/programmable_shuffle/README.md) |
| 2026-11-24 17:53:28.4555393-08:00 | `Novel counterintuitive theorem - Claude.pdf` | [A signal that every sampling rate can read as anything](analysis/series-and-sampling/universal_sampling/README.md) |
| 2026-11-24 18:20:06.2676088-08:00 | `Algorithm Proof Harmonic Series Theorem.pdf` | [The Algorithm-Proof Harmonic Series Theorem](analysis/series-and-sampling/algorithm_proof_harmonic_series/README.md) |
| 2026-11-24 18:21:24.3116983-08:00 | `Infinite Spreadsheet Theorem.pdf` | [The infinite spreadsheet paradox](analysis/series-and-sampling/infinite_spreadsheet/README.md) |

### [Gamma asymptotics and sinc integrals](analysis/special-function-identities/README.md)

The Stirling paper derives the same coefficients from Lagrange inversion, Taylor expansion and a degree-halving recurrence.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-11-25 15:15:04.6089510-08:00 | `Verify Integral Identities.pdf` | [Absolute integrals of products of sinc functions](analysis/special-function-identities/sinc_integrals/README.md) |
| 2026-11-25 15:27:33.3607783-08:00 | `Alternative Stirling Coefficients.pdf` | [Alternative expressions for the Stirling coefficients](analysis/special-function-identities/stirling_coefficient_formulas/README.md) |
| 2026-11-25 15:29:22.4396492-08:00 | `Alternative Stirling Coefficients (2).pdf` | [Alternative Stirling coefficients by coefficient extraction](analysis/special-function-identities/stirling_coefficient_formulas/README.md) |

### [Lorentz degree and coefficient positivity](analysis/lorentz-degree/README.md)

For powers of a quadratic, compare the bounded correction for positivity with the logarithmic cost of log-concavity. For scaled Chebyshev polynomials, the explicit rounding result gives the constant correction and the uniform law covers a wider family. The endpoint theorem compares a Gaussian multiplier with every endpoint coefficient. The ellipse papers distinguish aspects above and below the threshold.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-16 09:18:57.8941755-08:00 | `log_concavity_thresholds.zip` | [The extra cost of log-concavity under binomial smoothing](analysis/lorentz-degree/log_concavity_thresholds/README.md) |
| 2026-12-16 09:18:57.8971740-08:00 | `lorentz_degree_thresholds.zip` | [Exact Lorentz degree of a scaled Chebyshev family](analysis/lorentz-degree/lorentz_degree_thresholds/README.md) |
| 2026-12-16 09:18:57.9244063-08:00 | `positive-powers.zip` | [The bounded cost of making coefficients nonnegative](analysis/lorentz-degree/positive-powers/README.md) |
| 2026-12-16 09:18:57.9461498-08:00 | `proveit_lorentz_exact_ellipse_2026-11-30.zip` | [Exact Lorentz degrees in open ellipses](analysis/lorentz-degree/proveit_lorentz_exact_ellipse_2026-11-30/README.md) |
| 2026-12-16 09:18:57.9471497-08:00 | `proveit_lorentz_fixed_aspect_2026-11-30.zip` | [The fixed-aspect limit for elliptic Lorentz degree](analysis/lorentz-degree/proveit_lorentz_fixed_aspect_2026-11-30/README.md) |
| 2026-12-16 09:18:57.9580013-08:00 | `proveit_scaled_chebyshev_lorentz_2026-11-30.zip` | [The constant correction for scaled Chebyshev Lorentz degrees](analysis/lorentz-degree/proveit_scaled_chebyshev_lorentz_2026-11-30/README.md) |

### [Numerical ranges and perturbation trace formulas](analysis/numerical-range/README.md)

Read the Hilbert–Schmidt perturbation paper for the alternating-transpose estimate and the even-order trace formulas. Boundary dilations then extend the formulas to every order from two onward and yield estimates for regularized determinants.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:30.7303504-08:00 | `numerical_range_trace_measures_2026-12-01` | [Hilbert–Schmidt perturbations and numerical-range measures](analysis/numerical-range/numerical_range_trace_measures_2026-12-01/README.md) |
| 2026-12-02 19:52:45.1892487-08:00 | `numerical_range_all_order_traces` | [All-order trace measures and regularized determinants](analysis/numerical-range/numerical_range_all_order_traces/README.md) |

### [Regularity of optimal transport](analysis/optimal-transport/README.md)

Begin with the two-atom example for the cubic variation threshold. The two-cell optimization gives the excess cost needed to regain smoothness. Compare the simultaneous transport paper paired with integral Gram recovery for another coupling constraint.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:37.0857739-08:00 | `transport_regularity_research` | [Sharp variation thresholds for optimal transport maps](analysis/optimal-transport/transport_regularity_research/README.md) |

### [Rational and integral periodic orbits](analysis/rational-dynamics/README.md)

For integers, start with the single-fold representation of enumerable relations in a quadratic map. For rationals, compare the conditional degree-two threshold for symplectic maps with the four-bounce billiard construction on a nearly spherical degree-eight table.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:30.4730315-08:00 | `quadratic_dynamics_research` | [Integer periodic points of reversible quadratic maps](analysis/rational-dynamics/quadratic_dynamics_research/README.md) |
| 2026-12-01 21:16:30.5429790-08:00 | `symplectic_periodic_points_research` | [Rational periodic points of symplectic automorphisms](analysis/rational-dynamics/symplectic_periodic_points_research/README.md) |
| 2026-12-02 17:24:36.6638094-08:00 | `octic_billiard_research_2026-12-02` | [Rational four-bounce billiards near a sphere](analysis/rational-dynamics/octic_billiard_research_2026-12-02/README.md) |

### [Geometric sequences in small periodic sets](analysis/geometric-patterns/README.md)

Begin with fixed ratios and finite multiplier sets. Then allow both to vary with the step and use eventual domination to compare admissible rates of variation. The density-point converse explains the obstruction already present for a single dyadic sequence.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-03 10:51:55.6650417-08:00 | `simultaneous_geometric_holes` | [Simultaneous geometric patterns in small periodic open sets](analysis/geometric-patterns/simultaneous_geometric_holes/README.md) |

## [Logic, order and algebra](logic-and-algebra/README.md)

### [Set theory, computability and linear orders](logic-and-algebra/foundations/README.md)

Use the rational initial segment classification for the countable endpoint exception and the stationary-set invariant in the uncountable case.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-10 11:42:15.2136512-08:00 | `rational_initial_segments.zip` | [Rational initial segments via the Ulam matrix](logic-and-algebra/foundations/rational_initial_segments/README.md) |
| 2026-12-10 11:45:22.6859267-08:00 | `rational_initial_segments (1).zip` | [Rational initial segments and endpoint exceptions](logic-and-algebra/foundations/rational_initial_segments/README.md) |
| 2026-12-12 09:16:06.6853287-08:00 | `beyond_zfc.zip` | [Real parameters beyond ZFC](logic-and-algebra/foundations/beyond_zfc/README.md) |
| 2026-12-12 10:48:12.2956215-08:00 | `jump_ideal_rigidity.zip` | [Rigidity of jump ideals](logic-and-algebra/foundations/jump_ideal_rigidity/README.md) |

### [Eventual domination and hyperoperators](logic-and-algebra/growth-orders/README.md)

Start with the constant-free exponential order. The two tetration papers use different operation sets. Follow them with the higher-hyperoperator study.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-02 21:08:00.4681121-08:00 | `exponential_domination_article.zip` | [Eventual domination of exponential polynomials](logic-and-algebra/growth-orders/constant-free-exponential-order/README.md) |
| 2026-12-02 21:18:46.8790522-08:00 | `constant-free-exponential-order.zip` | [Ordering constant-free exponential expressions](logic-and-algebra/growth-orders/constant-free-exponential-order/README.md) |
| 2026-12-02 21:23:00.7087189-08:00 | `tetration_domination_article.zip` | [Tetration, cofinality, and the ordinal ζ₀](logic-and-algebra/growth-orders/tetration_domination_article/README.md) |
| 2026-12-02 21:35:15.1833169-08:00 | `hyperoperators_domination_article.zip` | [Eventual domination across higher hyperoperators](logic-and-algebra/growth-orders/hyperoperators_domination_article/README.md) |
| 2026-12-03 08:56:25.8957426-08:00 | `tetration-eventual-domination.zip` | [Eventual domination of constant-free tetration expressions](logic-and-algebra/growth-orders/tetration-eventual-domination/README.md) |

### [Diophantine encodings of computation](logic-and-algebra/diophantine-computability/README.md)

The first paper models the rank and time of an event. The second models existence after each cutoff. The similar ZIP names denote different polynomial constructions.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-11-29 13:43:12.0046391-08:00 | `m26_diophantine.zip` | [Exact beep ranks and times for M26](logic-and-algebra/diophantine-computability/m26_diophantine/README.md) |
| 2026-11-29 13:44:18.5331215-08:00 | `m26_diophantine (1).zip` | [M26 and universal Diophantine solvability](logic-and-algebra/diophantine-computability/m26_diophantine_universal/README.md) |

### [Rational representations and direct finiteness of group algebras](logic-and-algebra/group-representations/README.md)

For local and rational representations, begin with the gap between dimension three and dimension four and its equivalence to rational polynomial solvability. For direct and stable finiteness, follow the conditional simple group construction to its application to cellular automata.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:30.8308906-08:00 | `nilpotent_representation_gap` | [The three–four dimension gap for nilpotent representations](logic-and-algebra/group-representations/nilpotent_representation_gap/README.md) |
| 2026-12-01 21:16:30.8979788-08:00 | `simple_group_dichotomy_research` | [Simple groups and characteristic-dependent direct finiteness](logic-and-algebra/group-representations/simple_group_dichotomy_research/README.md) |

### [Factorization lattices of fields and covers](logic-and-algebra/factorization-lattices/README.md)

Begin with the effective-field construction to distinguish computing the lattice of a given extension from deciding whether a proposed lattice can arise. The Hurwitz dessin paper gives a geometric construction using étale covers of one genus-fourteen curve.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:28.3575820-08:00 | `hurwitz_dessin_undecidability` | [Factorization lattices of uniform Hurwitz dessins](logic-and-algebra/factorization-lattices/hurwitz_dessin_undecidability/README.md) |
| 2026-12-03 10:51:53.7473323-08:00 | `effective_fields_undecidable_lattices` | [Undecidable intermediate-field lattice realization](logic-and-algebra/factorization-lattices/effective_fields_undecidable_lattices/README.md) |

## [Surreal numbers, surcomplex numbers and omnific integers](surreal-numbers/README.md)

### [SurrealNumbers research project](source-manifests/bundles/SurrealNumbers/README.md)

The supplied date belongs to the project folder. The [file inventory](source-manifests/archives-2026-12-16-07.tsv) preserves all member times separately. The foundations paper is the primary entry for this shared delivery. Use the [guide to subsequent results](surreal-numbers/REVIEW.md) to continue into the other collections.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-10-03 09:59:33.1225535-07:00 | `SurrealNumbers` | [Foundations](surreal-numbers/SurrealNumbers/docs/foundations-and-computation/foundations/README.md) · [All 69 reports and shared materials](source-manifests/bundles/SurrealNumbers/README.md) · [Lean modules](surreal-numbers/SurrealNumbers/Surreal/README.md) |

**[Surreal numbers and omnific arithmetic](surreal-numbers/SurrealNumbers/docs/surreal/README.md)**

[A square-root obstruction to evaluating increasing Hahn series at ω](surreal-numbers/SurrealNumbers/docs/surreal/hahn-evaluation-at-omega/README.md) · [Gonshor's Product-Birthday Conjecture for ordinal-support series](surreal-numbers/SurrealNumbers/docs/surreal/gonshor-product-birthdays/README.md) · [A Laurent-series case of Gonshor's birthday conjecture](surreal-numbers/SurrealNumbers/docs/surreal/gonshor-laurent-birthdays/README.md) · [Canonical forms need not be subgraphs](surreal-numbers/SurrealNumbers/docs/surreal/canonical-forms-need-not-be-subgraphs/README.md) · [A countable genetic cut across the finite–infinite gap](surreal-numbers/SurrealNumbers/docs/surreal/genetic-gaps-and-primitives/README.md) · [A Number-Valued Broadcast Sum of Surreal Sequences](surreal-numbers/SurrealNumbers/docs/surreal/broadcast-sum-of-surreal-sequences/README.md) · [Cofinal displacement and the rigidity of exponential automorphisms](surreal-numbers/SurrealNumbers/docs/surreal/exponential-automorphism-rigidity/README.md) · [Gamma functions over the surreals: a sharp convexity classification](surreal-numbers/SurrealNumbers/docs/surreal/gamma-functions/README.md) · [Tail-spans and differential transcendence in surreal and surcomplex Hahn fields](surreal-numbers/SurrealNumbers/docs/surreal/tail-spans-and-differential-transcendence/README.md) · [Hahn-valued measures and probability: strong atomicity, coefficientwise extension, and hidden negative mass](surreal-numbers/SurrealNumbers/docs/surreal/hahn-valued-measures-and-probability/README.md) · [Surreal Markov generators at every valuation scale](surreal-numbers/SurrealNumbers/docs/surreal/markov-generators-at-every-scale/README.md) · [Transcendence over bounded-support Hahn series](surreal-numbers/SurrealNumbers/docs/surreal/transcendence-over-bounded-support/README.md) · [Diagonal matrix scaling at surreal scales](surreal-numbers/SurrealNumbers/docs/surreal/matrix-scaling-at-surreal-scales/README.md) · [Surreal vector and tensor fields in every dimension](surreal-numbers/SurrealNumbers/docs/surreal/vector-and-tensor-fields/README.md) · [Euclidean three-space and the rotation group over the surreals](surreal-numbers/SurrealNumbers/docs/surreal/euclidean-three-space/README.md) · [Finite surreal probability, log-odds and conditioning](surreal-numbers/SurrealNumbers/docs/surreal/finite-surreal-probability/README.md) · [Polytopes at surreal scales](surreal-numbers/SurrealNumbers/docs/surreal/polytopes-at-surreal-scales/README.md) · [The surreal numbers as a real vector space](surreal-numbers/SurrealNumbers/docs/surreal/real-vector-space-structure/README.md) · [Omnific integers and omnific–Diophantine geometry](surreal-numbers/SurrealNumbers/docs/surreal/omnific-diophantine-geometry/README.md) · [Set-sized quotients of the omnific integers](surreal-numbers/SurrealNumbers/docs/surreal/set-sized-quotients-of-omnific-integers/README.md) · [Omnific-preserving automorphisms](surreal-numbers/SurrealNumbers/docs/surreal/omnific-preserving-automorphisms/README.md) · [Independent surreal copies and arithmetic intersections](surreal-numbers/SurrealNumbers/docs/surreal/independent-surreal-copies/README.md) · [Omnific groups and lattices](surreal-numbers/SurrealNumbers/docs/surreal/omnific-groups-and-lattices/README.md) · [Discrete initial subgroups and omnific normalization](surreal-numbers/SurrealNumbers/docs/surreal/discrete-initial-subgroups-and-omnific-normalization/README.md) · [Exact precision and algebraic rigidity of omnific continued fractions](surreal-numbers/SurrealNumbers/docs/surreal/omnific-continued-fractions/README.md) · [Self-embeddings of the surreal numbers](surreal-numbers/SurrealNumbers/docs/surreal/surreal-self-embeddings/README.md)

**[Surcomplex analysis, geometry and algebra](surreal-numbers/SurrealNumbers/docs/surcomplex/README.md)**

[Surcomplex analysis: holomorphic functions on the surcomplex field](surreal-numbers/SurrealNumbers/docs/surcomplex/analysis/README.md) · [Infinitesimal analytic geometry over the surcomplex numbers](surreal-numbers/SurrealNumbers/docs/surcomplex/analytic-geometry/README.md) · [Finite Hahn deformations: division, conservation of multiplicity, residue duality](surreal-numbers/SurrealNumbers/docs/surcomplex/finite-deformations/README.md) · [Jordan separation, Cauchy theory, and Stokes calculus on the surcomplex plane](surreal-numbers/SurrealNumbers/docs/surcomplex/contours-and-stokes/README.md) · [Global support obstructions: moving divisors, Mittag–Leffler, and a Picard dichotomy](surreal-numbers/SurrealNumbers/docs/surcomplex/global-divisors/README.md) · [Surcomplex polynomial algebra: root geometry, Newton profiles, residue duality](surreal-numbers/SurrealNumbers/docs/surcomplex/polynomial-algebra/README.md) · [Trigonometry on the surcomplex plane](surreal-numbers/SurrealNumbers/docs/surcomplex/trigonometry/README.md) · [Differential algebra and differential equations over the surreal and surcomplex numbers](surreal-numbers/SurrealNumbers/docs/surcomplex/differential-equations/README.md) · [Rank-one non-Archimedean analytic geometry inside the surcomplex numbers](surreal-numbers/SurrealNumbers/docs/surcomplex/rank-one-berkovich/README.md) · [Surcomplex spectral theory: singular values, infinitesimal rank, multiscale stability](surreal-numbers/SurrealNumbers/docs/surcomplex/spectral-theory/README.md) · [Surcomplex dynamics: linearization thresholds, periods, and normal forms](surreal-numbers/SurrealNumbers/docs/surcomplex/dynamics-and-normal-forms/README.md) · [Nonabelian support obstructions: a matrix Cousin criterion and the surcomplex Riemann–Hilbert problem](surreal-numbers/SurrealNumbers/docs/surcomplex/nonabelian-support/README.md) · [Cofinality, factorization and scalar extension for entire Hahn functions at arbitrary rank](surreal-numbers/SurrealNumbers/docs/surcomplex/entire-functions-at-arbitrary-rank/README.md) · [Holonomic rigidity for entire Hahn functions: a sharp order-unit criterion for dilations](surreal-numbers/SurrealNumbers/docs/surcomplex/holonomic-rigidity-for-entire-hahn-functions/README.md) · [Hahn–Tate uniformization at arbitrary valuation rank](surreal-numbers/SurrealNumbers/docs/surcomplex/hahn-tate-uniformization/README.md) · [Infinite-dimensional Hahn spectral theory: infinitesimal thickening, range defects, and algebra-relative spectra](surreal-numbers/SurrealNumbers/docs/surcomplex/infinite-dimensional-hahn-spectral-theory/README.md) · [Expanding polynomial dynamics over surreal and surcomplex fields: exact symbolic fibers and the order-unit obstruction](surreal-numbers/SurrealNumbers/docs/surcomplex/expanding-polynomial-dynamics/README.md) · [Positivity without a positive measure: Hahn–Herglotz normalization and strict moment hierarchies in surcomplex analysis](surreal-numbers/SurrealNumbers/docs/surcomplex/hahn-herglotz-positivity/README.md) · [Sharp moment reconstruction at surreal scales: collision geometry, optimal precision, and Hahn-supported inversion](surreal-numbers/SurrealNumbers/docs/surcomplex/prony-reconstruction-at-surreal-scales/README.md) · [Finite certificates for surcomplex Wick summability: valuation balancing, connected obstructions, and multiscale Gaussian perturbations](surreal-numbers/SurrealNumbers/docs/surcomplex/wick-summability-certificates/README.md) · [Three duals at surreal scales: completion, strong maps and valuation continuity](surreal-numbers/SurrealNumbers/docs/surcomplex/three-duals-of-hahn-vector-spaces/README.md) · [Hidden negative directions of Hermitian forms](surreal-numbers/SurrealNumbers/docs/surcomplex/hidden-negative-hermitian-directions/README.md) · [Automorphisms of the surcomplex field](surreal-numbers/SurrealNumbers/docs/surcomplex/surcomplex-field-automorphisms/README.md) · [The first-κ coefficients: omitted types and completion in Hahn fields](surreal-numbers/SurrealNumbers/docs/surcomplex/first-kappa-coefficients/README.md) · [A single dilation recovers Hahn support](surreal-numbers/SurrealNumbers/docs/surcomplex/single-dilation-hahn-support/README.md) · [Gamma and zeta over the surcomplex numbers](surreal-numbers/SurrealNumbers/docs/surcomplex/gamma-and-zeta-functions/README.md) · [Hilbert geometry at surreal scales](surreal-numbers/SurrealNumbers/docs/surcomplex/hahn-hilbert-geometry/README.md) · [Dilation rigidity of surreal numbers and omnific integers](surreal-numbers/SurrealNumbers/docs/surcomplex/autonomous-dilation-relations/README.md)

**[Surquaternion algebra and geometry](surreal-numbers/SurrealNumbers/docs/surquaternions/README.md)**

[Surquaternions: algebra, infinitesimal geometry, and support-controlled analysis](surreal-numbers/SurrealNumbers/docs/surquaternions/surquaternions/README.md)

**[Surreal scales in physics](surreal-numbers/SurrealNumbers/docs/physics/README.md)**

[Surreal scalars in theoretical physics: black-hole singularities, asymptotic structure, and the limits of replacing the scalar field](surreal-numbers/SurrealNumbers/docs/physics/surreal-scalars-and-spacetime/README.md) · [Surreal scales in quantum theory and gauge models](surreal-numbers/SurrealNumbers/docs/physics/quantum-and-gauge-scale-reductions/README.md)

**[Foundations and computation with surreals](surreal-numbers/SurrealNumbers/docs/foundations-and-computation/README.md)**

[Foundations for surreal and surcomplex mathematics](surreal-numbers/SurrealNumbers/docs/foundations-and-computation/foundations/README.md) · [Surreal and surcomplex numbers in symbolic computer algebra](surreal-numbers/SurrealNumbers/docs/foundations-and-computation/computer-algebra/README.md) · [Computable surreal numbers, merged and reconciled](surreal-numbers/SurrealNumbers/docs/foundations-and-computation/computable-surreals/README.md) · [Surreal fields across set-theoretic universes](surreal-numbers/SurrealNumbers/docs/foundations-and-computation/surreal-fields-across-universes/README.md) · [Birthday cutoffs and hereditary sets](surreal-numbers/SurrealNumbers/docs/foundations-and-computation/birthday-cutoffs-and-hereditary-sets/README.md) · [Definable surreal numbers and omnific integers](surreal-numbers/SurrealNumbers/docs/foundations-and-computation/definable-surreals-and-omnific-integers/README.md) · [Notations for omnific integers](surreal-numbers/SurrealNumbers/docs/foundations-and-computation/omnific-notations/README.md) · [Critical-point defects in surreal arithmetic](surreal-numbers/SurrealNumbers/docs/foundations-and-computation/large-cardinal-embeddings-and-normal-forms/README.md) · [Exponential relations over omnific integers](surreal-numbers/SurrealNumbers/docs/foundations-and-computation/exponential-relations-over-omnific-integers/README.md) · [Lexicographic orders of well-orderings of the surreal numbers](surreal-numbers/SurrealNumbers/docs/foundations-and-computation/surreal-well-orders/README.md) · [Polish models of omnific arithmetic](surreal-numbers/SurrealNumbers/docs/foundations-and-computation/polish-models-of-omnific-arithmetic/README.md) · [A Cantor space of surreal subfields](surreal-numbers/SurrealNumbers/docs/foundations-and-computation/cantor-families-of-surreal-subfields/README.md)

### [Surreal and surcomplex distance geometry](surreal-numbers/distance-geometry/README.md)

The distance-graph, automatic rigidity and three-space papers form a trilogy in that order. The coloring paper falls between the last two timestamps and addresses a separate question.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-12 15:17:03.6698820-08:00 | `surcomplex_distance_graphs.zip` | [Recovering the surcomplex plane from distances](surreal-numbers/distance-geometry/surcomplex_distance_graphs/README.md) |
| 2026-12-12 15:54:18.4230889-08:00 | `surcomplex_rigidity.zip` | [Automatic rigidity of surcomplex distance graphs](surreal-numbers/distance-geometry/surcomplex_rigidity/README.md) |
| 2026-12-12 16:34:09.1185666-08:00 | `surcomplex_coloring.zip` | [Coloring the surcomplex plane at separated scales](surreal-numbers/distance-geometry/surcomplex_coloring/README.md) |
| 2026-12-12 18:27:25.1814918-08:00 | `surreal_space_rigidity.zip` | [Monomial distance rigidity in surreal three-space](surreal-numbers/distance-geometry/surreal_space_rigidity/README.md) |
| 2026-12-14 15:05:14.7774457-08:00 | `surcomplex_extensions.zip` | [Extending near-isometries of the surcomplex plane](surreal-numbers/distance-geometry/surcomplex_extensions/README.md) |

### [Omnific integers and Hahn series](surreal-numbers/omnific-integers/README.md)

The archive times match the authors’ numbering I–V, from polynomial towers through refinement, common multiples, matrix groups and shear lengths. The December 17 monograph continues III and V. The squares paper is a separate study of representations in the same ring.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-12 11:32:53.1339501-08:00 | `omnific_towers.zip` | [Polynomial towers in the omnific integers](surreal-numbers/omnific-integers/omnific_towers/README.md) |
| 2026-12-12 12:34:11.9416313-08:00 | `omnific_refinement.zip` | [Refinement and divisor classes in Hahn series](surreal-numbers/omnific-integers/omnific_refinement/README.md) |
| 2026-12-12 13:16:12.2939599-08:00 | `omnific_intersections.zip` | [Common multiples of omnific integers](surreal-numbers/omnific-integers/omnific_intersections/README.md) |
| 2026-12-12 14:05:20.5226988-08:00 | `omnific_matrix_groups.zip` | [Rank and quotients of omnific matrix groups](surreal-numbers/omnific-integers/omnific_matrix_groups/README.md) |
| 2026-12-12 14:41:00.3292571-08:00 | `omnific_lengths.zip` | [Shear lengths over the omnific integers](surreal-numbers/omnific-integers/omnific_lengths/README.md) |
| 2026-12-17 07:01:51.6145777-08:00 | `omnific_divisors_syzygies.zip` | [Divisorial intersections, syzygies and unipotent factorizations](surreal-numbers/omnific-integers/omnific_divisors_syzygies/README.md) |
| 2026-12-17 07:02:58.4880871-08:00 | `omnific_squares.zip` | [Sums of squares of omnific integers](surreal-numbers/omnific-integers/omnific_squares/README.md) |

## [Physics](physics/README.md)

### [Computability of Gibbs traces and thermal thresholds](physics/computable-thermodynamics/README.md)

Compare the degree-seven and degree-six constructions with the quintic Gibbs families to see which spectral data can remain fixed. Read both Hagedorn papers before the complex-temperature study, which builds on their real thresholds. The moment transition paper keeps the Gibbs state computable while placing the halting problem in an occupation moment.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:31.1876776-08:00 | `complex_temperature_singularities` | [Programmable complex-temperature singularities](physics/computable-thermodynamics/complex_temperature_singularities/README.md) |
| 2026-12-01 21:16:31.2909331-08:00 | `gapped_polynomial_thermodynamics_2026-11-30` | [Noncomputable equilibrium for a degree-six sum of squares](physics/computable-thermodynamics/gapped_polynomial_thermodynamics_2026-11-30/README.md) |
| 2026-12-01 21:16:31.3745044-08:00 | `hagedorn_threshold_research` | [Hagedorn thresholds of second-jump degree](physics/computable-thermodynamics/hagedorn_threshold_research/README.md) |
| 2026-12-01 21:16:31.6765428-08:00 | `noncomputable_thermal_equilibrium` | [Noncomputable equilibrium with four-mode interactions](physics/computable-thermodynamics/noncomputable_thermal_equilibrium/README.md) |
| 2026-12-01 21:16:31.9720364-08:00 | `polynomial_gibbs_trace_2026-11-30` | [Quintic Gibbs traces with prescribed Turing degree](physics/computable-thermodynamics/polynomial_gibbs_trace_2026-11-30/README.md) |
| 2026-12-01 21:16:32.0005652-08:00 | `programmable_hagedorn_temperatures` | [Programmable Hagedorn temperatures](physics/computable-thermodynamics/programmable_hagedorn_temperatures/README.md) |
| 2026-12-01 21:16:33.3197389-08:00 | `turing_complete_bosonic_thermodynamics_2026-11-30` | [Turing-complete thermodynamics with a homogeneous selector](physics/computable-thermodynamics/turing_complete_bosonic_thermodynamics_2026-11-30/README.md) |
| 2026-12-01 21:16:36.8907070-08:00 | `research_theorems_2026-11-30` | [Enumerable Turing degrees in degree-seven thermal systems](physics/computable-thermodynamics/thermal-degrees/README.md) · [Study 270 · Exact discovery of integer causal models from covariance](combinatorics-and-probability/integer-unmixing/integer-causal-recovery/README.md) · [Shared material](source-manifests/bundles/research_theorems_2026-11-30/README.md) |
| 2026-12-02 10:52:26.1400914-08:00 | `thermal_moment_transition` | [Halting-complete occupation moments in a computable Gibbs state](physics/computable-thermodynamics/thermal_moment_transition/README.md) |

### [Spectral gaps and ground-state computability](physics/quantum-spectra/README.md)

Begin with reversible chains, where the equilibrium is known and the gap carries information. In the Chern-number construction the gap is fixed while the ground-state block must be found. The planar product-state reduction instead distinguishes real, rational and local solutions.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:31.1111348-08:00 | `arithmetically_universal_relaxation_spectra` | [Undecidable gaps in reversible relaxation spectra](physics/quantum-spectra/arithmetically_universal_relaxation_spectra/README.md) |
| 2026-12-01 21:16:31.1561361-08:00 | `chern_computability` | [Computability of ground-state Chern numbers](physics/quantum-spectra/chern_computability/README.md) |
| 2026-12-01 21:16:33.1402010-08:00 | `rational_product_ground_states` | [Study 284 · Rational product states on planar quantum systems](physics/quantum-spectra/rational_product_ground_states/README.md) |

### [Fermionic kinetic energy and matrix currents](physics/fermionic-currents/README.md)

Start with the line inequality in Sharp kinetic energy with matrix currents. On the ring, compare the holonomy correction for positive and vanishing density. On the flat torus, the Clifford-current paper adds a commutator cost and an exact shell-filling rule.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:32.4779739-08:00 | `proveit_holonomy_and_quantum_queries_2026-12-01` | [Fermionic kinetic energy and holonomy on a ring](physics/fermionic-currents/holonomy-energy/README.md) · [Study 273 · Query complexity of irreducible permutation oracles](complexity-theory/computation-and-information/query-complexity/permutation-queries/README.md) · [Shared material](source-manifests/bundles/proveit_holonomy_and_quantum_queries_2026-12-01/README.md) |
| 2026-12-01 21:16:32.8380756-08:00 | `proveit_new_results_2026-12-01` | [Curvature costs and shell filling for Clifford currents](physics/fermionic-currents/clifford-currents/README.md) · [Observation budgets for disordered tree reconstruction](combinatorics-and-probability/tree-reconstruction/disordered-tree-budgets/README.md) · [Shared material](source-manifests/bundles/proveit_new_results_2026-12-01/README.md) |

### [Quantum correlations and bosonic channels](physics/quantum-information/README.md)

Start with the copy-cost paper for the weighted donor identity. Then compare the Gaussian entropy windows of biased recombination with the rare-branch entanglement threshold. For communication, choose passive bosonic mixers for independent ports or the qubit-bath paper for correlated noise.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:31.5130492-08:00 | `minimax_bosonic_networks_2026-12-01` | [Minimax entropy in passive bosonic networks](physics/quantum-information/minimax_bosonic_networks_2026-12-01/README.md) |
| 2026-12-01 21:16:32.9581852-08:00 | `quantum_decorrelation_2026-11-28` | [The exact copy cost of quantum decorrelation](physics/quantum-information/quantum_decorrelation_2026-11-28/README.md) |
| 2026-12-01 21:16:33.0972151-08:00 | `quantum_recombination_phase_transition` | [Entanglement thresholds in quantum recombination](physics/quantum-information/quantum_recombination_phase_transition/README.md) |

### [Quantum codes from quadratic residues](physics/prime-quantum-codes/README.md)

Use the 17-prime example to see how 15 output qubits protect two logical qubits against three erasures. Then read the real-character GRH argument for the open Gilbert–Varshamov region.

These papers arrived in mixed sources. Follow the [topic guide](physics/prime-quantum-codes/README.md) or [paper index](source-manifests/bundle-papers.tsv) to their entries.

### [Computability of particle averages in fluid flows](physics/fluid-dynamics/README.md)

Begin with the computation embedded in the flow and the observable that reads its persistent state. Then compare individual particle averages with the ensemble construction, where computable finite-time values can converge to a noncomputable limit.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-12-01 21:16:36.1570418-08:00 | `fluid_averages_research` | [Undecidable particle averages in one forced Navier–Stokes flow](physics/fluid-dynamics/fluid_averages_research/README.md) |

### [Newtonian dynamics and gravitational fields](physics/classical-mechanics/README.md)

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-11-24 09:06:36.4132156-08:00 | `Novel theorem proposal.pdf` | [The inescapable landscape paradox](physics/classical-mechanics/inescapable_landscape/README.md) |
| 2026-11-24 09:08:32.2622335-08:00 | `Gravity Machine Theorem.pdf` | [The arbitrarily light gravity machine theorem](physics/classical-mechanics/light_gravity_machine/README.md) |

### [Null-cone quantum gravity](physics/null-cone-gravity/README.md)

Start with the shell and electric-flux papers for specific examples. The two similarly named extensions develop distinct models of matter, continuation and information transfer.

| Modified (Pacific) | Original source | Study and reading copies |
| --- | --- | --- |
| 2026-11-27 15:05:29.2580972-08:00 | `null-cone-gravity-extensions.zip` | [Collapse clocks for superposed shell arrival times](physics/null-cone-gravity/collapse-clocks/README.md) · [A regular spherical core for null-cone amplitudes](physics/null-cone-gravity/regular-core/README.md) · [Shared material](source-manifests/bundles/null-cone-gravity-extensions/README.md) |
| 2026-11-27 15:06:13.0592359-08:00 | `null_cone_electric_flux.zip` | [Electric flux on a finite null region](physics/null-cone-gravity/null_cone_electric_flux/README.md) |
| 2026-11-27 15:27:19.6084378-08:00 | `null_cone_gravity_extension.zip` | [Matter and interior continuation on null cones](physics/null-cone-gravity/null_cone_gravity_extension/README.md) |
| 2026-11-27 15:27:51.9496610-08:00 | `null_cone_gravity_extension(1).zip` | [Causal continuation and radiation in null-cone gravity](physics/null-cone-gravity/null_cone_gravity_extension_causal/README.md) |
