# Complexity theory and algorithms

[Library](../README.md) · [Source archive dates](../REGISTRY.md) · [Overview PDF](complexity-overview.pdf) · [Overview LaTeX source](complexity-overview.tex)

The overview covers **363 studies in 334 main papers across 8 areas and 41 topics** and a vector-bundle supplement. There are 332 package directories in this subject. The SAT area contains 36 manuscripts and seven companion packages with separate data and checks. Some studies link to papers filed under their primary problem in other subjects. Each numbered entry links to its manuscript and states the hypotheses. Several entries may point to different results in the same paper. The package guides also locate the corresponding code and examples. Part IV traces the external inputs from OpenAI, Anthropic and Hexagon. The statements are research claims. The [finite checks](research_checks.py) verify selected identities and boundary cases, including the interval for the binary wreath exponent.

The [additional finite checks](review_checks.py) exercise colored paths, relation encodings, the exceptional transvection, matching marginals and compressed probes. Run them with a standard Python 3.10 or newer interpreter. These checks cover examples and boundary cases.

[Arithmetic checks](arithmetic_checks.py) compare balanced odd-prime searches with direct dependence tests, check class-number stopping boundaries and verify signed resets with exact fractions. The [prime-power projector check](counting/projected-counting/projected_constraint_counting/check_projector.py) tests the sharp degree formula.

## Shared manuscripts

Several study numbers can lead to the same theorem sequence. Select the entry for the question of interest.

- [Space simulation by paging and replay](computation-and-information/models-and-reductions/random_access_space_2026-12-02/README.md) · studies 55, 56
- [Sign-rank of finite projective incidence](computation-and-information/sign-rank/projective_signrank_2026-12-02/README.md) · studies 58, 59
- [Inverse Fisher geometry of population recovery](computation-and-information/population-recovery/inverse_fisher_population_recovery_2026-12-03/README.md) · studies 68, 69
- [Integral Gram factors and minimum length](algebra-and-transforms/computational-number-theory/integral-gram-factors/README.md) · studies 76, 77
- [Incidence products on product posets](algebra-and-transforms/algebra-multiplication/incidence_complexity/README.md) · studies 90, 91
- [Path algebra bounds from instance structure](algebra-and-transforms/algebra-multiplication/path_algebra_instance_law/README.md) · studies 93, 94
- [Dynamic inversion, delays and fault oracles](matrices/matrix-algorithms/dynamic_fault_tolerant_matrix_inverse_complexity/README.md) · studies 108, 316
- [Exact scalar attention from losses to tied layers](matrices/matrix-products/attention-loss/README.md) · studies 118, 314
- [Determinant series and their coefficients](matrices/matrix-functions/determinant_coefficient_complexity/README.md) · studies 134, 139
- [Affine defect on arbitrary spectra](matrices/matrix-functions/affine_defect_arbitrary_spectra/README.md) · studies 131, 132
- [Grouping tests for growing numbers of parties](tensors/coarsening/tensor_coarsening_hierarchy_2026-12-01/README.md) · studies 179, 180
- [Counting with connectivity gates](counting/graph-algorithms/connectivity_complexity_breakthrough/README.md) · studies 187, 188, 189
- [Hamiltonian counting by block rank](counting/permanents/block_local_hamiltonian_2026-12-02/README.md) · studies 199, 200, 201
- [Permanent hardness on two-point spectra](counting/permanents/spectral_permanent_no_exceptions_2026-12-01/README.md) · studies 204, 205
- [Global constraints in Pfaffian networks](counting/integer-counting/pfaffian_monoid_complexity/README.md) · studies 213, 215
- [Cubic team games and rational equilibrium](games-and-optimization/games/three_player_equilibrium/README.md) · studies 249, 250, 255
- [Class group structure, certificates and prescribed relations](algebra-and-transforms/computational-number-theory/class_group_certificates_2026-12-02/README.md) · studies 275, 276
- [Smooth forms and the class-number algorithm](algebra-and-transforms/computational-number-theory/smooth_forms_class_numbers_2026-12-02/README.md) · studies 278, 279
- [Noisy pairings, tensors and polynomials](computation-and-information/query-complexity/optimal_noisy_tensor_polynomial_recovery/README.md) · studies 307, 308

The two matrix-budget constants, their shape laws and the numerical checks originally supplied alongside Study 252 are discussed in [Study 11 · How far matrix batch costs depart from additivity](tensors/rank-and-data-movement/matrix-batches/README.md). The game paper gives the certificate construction.

## Find a paper by problem

The first three parts of the overview cover studies 01–38. Part IV explains the external results. Part V covers studies 39–263. Part VI covers studies 264–317. Its [list on observations and recovery](complexity-overview.pdf#page=143) connects the results on sampling and queries to [computational number theory](algebra-and-transforms/computational-number-theory/README.md), [query complexity](computation-and-information/query-complexity/README.md) and [inference](hardness-and-inference/inference-hardness/README.md). The [fourth list in Part VI](complexity-overview.pdf#page=148) covers scalar attention, parallel matrix functions, dynamic faults and entropy rates. In [Part VII](complexity-overview.pdf#page=151), studies 318–360 cover subexponential SAT, with separate reading lists for [reductions and packing](complexity-overview.pdf#page=152), [kernels and schedules](complexity-overview.pdf#page=160) and [geometry and matrix algorithms](complexity-overview.pdf#page=168). The [SAT comparison](subexponential-sat/README.md) relates the October reports to [Study 18 on incidence blocks](counting/sat/subexponential_sat/subexponential_sat.pdf) and [Study 360 on balanced rectangular grids](subexponential-sat/adaptive-contraction/balanced_grids/balanced_grids.pdf) ([TeX](subexponential-sat/adaptive-contraction/balanced_grids/balanced_grids.tex)). Papers supplied together are linked in the [bundle directory](../source-manifests/bundles/README.md). The links below follow each paper’s main problem.

[Part VIII](complexity-overview.pdf#page=177) follows rectangular multiplication into three applications. See [Study 361 on gated attention, ridge regression and conic optimization](matrices/matrix-products/attention_learning_optimization_complexity/README.md), [Study 362 on Ore products, holonomic recurrences and Hermite–Padé approximation](algebra-and-transforms/algebra-multiplication/ore_holonomic_pade_complexity/README.md) and [Study 363 on polynomial matrix bases, composition and Sylvester systems](matrices/matrix-products/polynomial_matrix_multivariate_sylvester_complexity/README.md). The overview compares the two approximant constructions and identifies claims that need additional hypotheses or proof.

Choose an area for a guided reading list, or go straight to a topic. Package counts use the folder that holds the files. Study counts follow the question studied, including cross-references to other subjects.

| Area | Packages | Studies | Direct topic links |
| --- | ---: | ---: | --- |
| [Computation and information](computation-and-information/README.md) | 46 | 58 | [Boolean and arithmetic circuits](computation-and-information/circuits/README.md) · [Counting and lower bounds for dense circuits](computation-and-information/cnf-counting/README.md) · [Automata, search and proof systems](computation-and-information/models-and-reductions/README.md) · [Sign-rank of projective incidence](computation-and-information/sign-rank/README.md) · [Queries, testing and Boolean degree](computation-and-information/query-complexity/README.md) · [Channel inference and population recovery](computation-and-information/population-recovery/README.md) |
| [Algebra and transforms](algebra-and-transforms/README.md) | 50 | 59 | [Computational number theory and lattice algorithms](algebra-and-transforms/computational-number-theory/README.md) · [Discrete logarithms](algebra-and-transforms/discrete-logarithms/README.md) · [Algorithms for ordinal arithmetic](algebra-and-transforms/ordinal-arithmetic/README.md) · [Fourier algorithms and convolution](algebra-and-transforms/fourier-algorithms/README.md) · [Algebra multiplication and quivers](algebra-and-transforms/algebra-multiplication/README.md) · [Quantum simulation and observables](algebra-and-transforms/quantum-computation/README.md) |
| [Matrix algorithms and functions](matrices/README.md) | 51 | 54 | [Rectangular products and graph speedups](matrices/matrix-algorithms/README.md) · [Product correction, chains and powering](matrices/matrix-products/README.md) · [Graph structure and matrix algorithms](matrices/graph-matrices/README.md) · [Spectral invariants and matrix functions](matrices/matrix-functions/README.md) · [Sparse and structured linear algebra](matrices/sparse-matrix-functions/README.md) |
| [Tensor rank and conversion](tensors/README.md) | 46 | 46 | [Tensors, matrices and data movement](tensors/rank-and-data-movement/README.md) · [Tensor network contraction](tensors/networks/README.md) · [Graph tensors and shared resources](tensors/graph-tensors/README.md) · [Tensor conversion rates and decision problems](tensors/conversion/README.md) · [Coarsening and tensor spectra](tensors/coarsening/README.md) · [Tensor crossings and partial-transpose rank](tensors/tensor-crossings/README.md) |
| [Exact and approximate counting](counting/README.md) | 48 | 52 | [SAT, Max-SAT and circuit counting](counting/sat/README.md) · [Projected counting and sampling](counting/projected-counting/README.md) · [Graph algorithms and exact counting](counting/graph-algorithms/README.md) · [Permanents and Hamiltonian sums](counting/permanents/README.md) · [Integer constraints, flows and matroids](counting/integer-counting/README.md) · [Partition functions and interaction rank](counting/partition-functions/README.md) |
| [Subexponential SAT and exact contraction](subexponential-sat/README.md) | 43 | 43 | [SAT algorithms, density and exponent barriers](subexponential-sat/sat-algorithms/README.md) · [Recovery precision and collision packing](subexponential-sat/precision-and-packing/README.md) · [Cauchy modes and exact kernel algorithms](subexponential-sat/cauchy-kernels/README.md) · [Adaptive schedules and contraction trees](subexponential-sat/adaptive-contraction/README.md) · [Affine geometry and support certificates](subexponential-sat/affine-plans/README.md) · [Rectangular products and degree-sensitive contraction](subexponential-sat/rectangular-contraction/README.md) |
| [Hardness and exact inference](hardness-and-inference/README.md) | 31 | 33 | [Matching and spanning tree hardness](hardness-and-inference/matching-hardness/README.md) · [Expected determinants and independence](hardness-and-inference/expected-determinants/README.md) · [Gaussian, optical and local inference](hardness-and-inference/inference-hardness/README.md) · [Spin systems and local observables](hardness-and-inference/spin-models/README.md) |
| [Games and optimization](games-and-optimization/README.md) | 17 | 18 | [Equilibria and stochastic games](games-and-optimization/games/README.md) · [Integer, convex and semidefinite optimization](games-and-optimization/optimization/README.md) |

## Corrections for studies 361–363

The [source ZIP](https://github.com/VladimirReshetnikov/frontier/blob/archives-2026-12-17-02/incoming/frontier-complexity-patches.zip) contains four proposed patches, two checks and a guide. The tagged copy preserves all seven files. [Part VIII](complexity-overview.pdf#page=177) summarizes the reviewed results under the papers’ multiplication and arithmetic assumptions.

- [361](matrices/matrix-products/attention_learning_optimization_complexity/README.md) uses the [Corollary 31 parameters](https://github.com/anthropics/formal-math/blob/main/3sum-apsp/PaperStatements.lean#L1774-L1795) and a five-piece SDP exponent. Its verifier checks both, including the small-constraint floor.
- [362](algebra-and-transforms/algebra-multiplication/ore_holonomic_pade_complexity/README.md) uses row-preserving stride slots and a separate square construction when fewer columns are available. Module 6 includes the [rectangular tests](algebra-and-transforms/algebra-multiplication/ore_holonomic_pade_complexity/check_362_folding.py).
- [363](matrices/matrix-products/polynomial_matrix_multivariate_sylvester_complexity/README.md) uses row reversal for Popov quotients and field-dependent sampling for Hermite pivots. The staircase witnesses distinguish explicit writes from scalar gates.

## Reading the longer comparisons in Parts I–III

### 01–05 · [Boolean and arithmetic circuits](computation-and-information/circuits/README.md)

Start with arithmetic circuits for size and depth, then compare lower bounds for restricted polynomial families. For sharper dimension-only interval bounds see [Fourier circuits](algebra-and-transforms/fourier-algorithms/fourier_depth/README.md).

### 06–11 · [Fourier algorithms and convolution](algebra-and-transforms/fourier-algorithms/README.md)

Choose between computing a transform, multiplying in the group algebra and sharing a circuit across many inputs. For finite groups, start with the general transform and batch bounds, then use the Bruhat construction for additional composition factors.

### 12–17 · [Tensors, matrices and data movement](tensors/rank-and-data-movement/README.md)

Identify the resource being charged. The papers cover tensor rank, arithmetic operations, word and bit costs, and transfers between memory levels. For joint rather than separate rectangular products, see [matrix batches](tensors/rank-and-data-movement/matrix-batches/matrix_batches.pdf).

### 18–21 · [SAT, Max-SAT and circuit counting](counting/sat/README.md)

For CNF, start with the parity and incidence paper. For ordered finite-state constraints, use the compiler. The Hamming-layer paper supplies the weighted score method used in graph deletion and coloring. See also [equilibrium selection](computation-and-information/models-and-reductions/tfnp_equilibria_oracle_lp/README.md) for the linear-clause reduction.

### 22–23 · [Projected counting and sampling](counting/projected-counting/README.md)

Start with the required output. Positive moments recover exact counts and level frequencies when diversity is small. The sampling algorithm uses an existence test and works even with many distinct positive multiplicities.

### 24–30 · [Graph algorithms and exact counting](counting/graph-algorithms/README.md)

Choose the class that must remain after vertex deletion. For paths and tours, distinguish finding a witness, listing distinct weights and counting every object. The bounded-degree and split papers share a vertex-cover routine and the signed [Hamming-layer method](counting/sat/layer_count/README.md).

### 31–33 · [Automata, search and proof systems](computation-and-information/models-and-reductions/README.md)

Check the available information first. The papers distinguish a syntax-checked alphabet encoding, explicit circuits, a violated constraint and a single message in an interactive proof.

### 34–35 · [Discrete logarithms](algebra-and-transforms/discrete-logarithms/README.md)

Choose by group. The binary-field package contains a [guide in English](algebra-and-transforms/discrete-logarithms/binary-logarithms/README.en.md), an alternative [vector-bundle argument](algebra-and-transforms/discrete-logarithms/binary-logarithms/paper/bundles/README.md) and Lean developments. Use the elliptic-curve paper for a point expressed in the subgroup of one generator.

### 36–37 · [Computational number theory and lattice algorithms](algebra-and-transforms/computational-number-theory/README.md)

Start with the lattice paper for exact lattice counts and the monograph for convolution, primality and relations among group elements. Check the computational model and cited inputs for each theorem.

### 38 · [Algorithms for ordinal arithmetic](algebra-and-transforms/ordinal-arithmetic/README.md)

Here CNF means Cantor normal form. For the expanded output see Sections 2–6. For lengths, symbols, powers and the linear-space tradeoff see Sections 7–9. For dominance and ordered products use Sections 10–12.

## Related topics

[Persistent sequences](../persistent-sequences/README.md) · [Unknot recognition](../unknot-recognition/README.md) · [Combinatorics of ordinal expressions](../combinatorics-and-probability/ordinal-expressions/README.md) · [X-ray tomography of knots and links](../geometry/tomography/README.md) · [Spectra of oriented Cayley graphs](../combinatorics-and-probability/cayley-graphs/README.md) · [Probability and statistical information](../combinatorics-and-probability/probability/README.md)
