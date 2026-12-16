# Complexity theory and algorithms

[Library](../README.md) · [Source archive dates](../REGISTRY.md) · [Overview PDF](complexity-overview.pdf) · [Overview LaTeX source](complexity-overview.tex)

The overview covers **263 main papers in 242 packages across 34 topics** and a vector-bundle supplement. Each numbered entry links to a manuscript and identifies its hypotheses. Part IV traces the external inputs from OpenAI, Anthropic and Hexagon. The statements are research claims. The [finite checks](research_checks.py) verify selected identities and boundary cases, including the interval for the binary wreath exponent.

## Find a paper by problem

The first three parts of the overview cover studies 01–38. Part IV explains the external results. Part V covers studies 39–263. A paper stays with its supporting files even when a package spans several topics. The links below follow each paper’s main problem.

### Computation and information

- [Boolean and arithmetic circuits](circuits/README.md) · 01–05, 39–47
- [Counting and lower bounds for dense circuits](cnf-counting/README.md) · 48–53
- [Automata, search and proof systems](models-and-reductions/README.md) · 31–33, 54–57
- [Sign-rank of projective incidence](sign-rank/README.md) · 58–59
- [Queries, testing and Boolean degree](query-complexity/README.md) · 60–65
- [Channel inference and population recovery](population-recovery/README.md) · 66–72

### Algebra and transforms

- [Computational number theory and lattice algorithms](computational-number-theory/README.md) · 36–37, 73–79
- [Fourier algorithms and convolution](fourier-algorithms/README.md) · 06–11, 80–89
- [Algebra multiplication and quivers](algebra-multiplication/README.md) · 90–100
- [Quantum simulation and observables](quantum-computation/README.md) · 101–105

### Matrix algorithms and functions

- [Rectangular products and graph speedups](matrix-algorithms/README.md) · 106–112
- [Product correction, chains and powering](matrix-products/README.md) · 113–122
- [Graph structure and matrix algorithms](graph-matrices/README.md) · 123–128
- [Spectral invariants and matrix functions](matrix-functions/README.md) · 129–144
- [Sparse and structured linear algebra](sparse-matrix-functions/README.md) · 145–153

### Tensor rank and conversion

- [Tensors, matrices and data movement](tensors/README.md) · 12–17, 154–160
- [Tensor network contraction](tensor-networks/README.md) · 161–164
- [Graph tensors and shared resources](graph-tensors/README.md) · 165–171
- [Tensor conversion rates and decision problems](tensor-conversion/README.md) · 172–177
- [Coarsening and tensor spectra](tensor-coarsening/README.md) · 178–186

### Exact and approximate counting

- [Graph algorithms and exact counting](graph-algorithms/README.md) · 24–30, 187–197
- [Permanents and Hamiltonian sums](permanents/README.md) · 198–207
- [Integer constraints, flows and matroids](integer-counting/README.md) · 208–215
- [Partition functions and interaction rank](partition-functions/README.md) · 216–220
- [Projected counting and sampling](projected-counting/README.md) · 22–23, 221

### Hardness and exact inference

- [Matching and spanning tree hardness](matching-hardness/README.md) · 222–226
- [Expected determinants and independence](expected-determinants/README.md) · 227–232
- [Gaussian, optical and local inference](inference-hardness/README.md) · 233–239
- [Spin systems and local observables](spin-models/README.md) · 240–247

### Games and optimization

- [Equilibria and stochastic games](games/README.md) · 248–255
- [Integer, convex and semidefinite optimization](optimization/README.md) · 256–263

### Dedicated topics in Parts I–III

- [SAT, Max-SAT and circuit counting](sat/README.md) · 18–21
- [Discrete logarithms](discrete-logarithms/README.md) · 34–35
- [Algorithms for ordinal arithmetic](ordinal-arithmetic/README.md) · 38

## Reading the longer comparisons in Parts I–III

### 01–05 · [Boolean and arithmetic circuits](circuits/README.md)

Start with arithmetic circuits for size and depth, then compare lower bounds for restricted polynomial families. For sharper dimension-only interval bounds see [Fourier circuits](fourier-algorithms/fourier_depth/README.md).

### 06–11 · [Fourier algorithms and convolution](fourier-algorithms/README.md)

Choose between computing a transform, multiplying in the group algebra and sharing a circuit across many inputs. For finite groups, start with the general transform and batch bounds, then use the Bruhat construction for additional composition factors.

### 12–17 · [Tensors, matrices and data movement](tensors/README.md)

Identify the resource being charged. The papers cover tensor rank, arithmetic operations, word and bit costs, and transfers between memory levels. For joint rather than separate rectangular products, see [matrix batches](fourier-algorithms/complexity_results/matrix_batches.pdf).

### 18–21 · [SAT, Max-SAT and circuit counting](sat/README.md)

For CNF, start with the parity and incidence paper. For ordered finite-state constraints, use the compiler. The Hamming-layer paper supplies the weighted score method used in graph deletion and coloring. See also [equilibrium selection](models-and-reductions/tfnp_equilibria_oracle_lp/README.md) for the linear-clause reduction.

### 22–23 · [Projected counting and sampling](projected-counting/README.md)

Start with the required output. Positive moments recover exact counts and level frequencies when diversity is small. The sampling algorithm uses an existence test and works even with many distinct positive multiplicities.

### 24–30 · [Graph algorithms and exact counting](graph-algorithms/README.md)

Choose the class that must remain after vertex deletion. For paths and tours, distinguish finding a witness, listing distinct weights and counting every object. The bounded-degree and split papers share a vertex-cover routine and the signed [Hamming-layer method](sat/layer_count/README.md).

### 31–33 · [Automata, search and proof systems](models-and-reductions/README.md)

Check the available information first. The papers distinguish a faithful alphabet encoding, explicit circuits, a violated constraint and a single message in an interactive proof.

### 34–35 · [Discrete logarithms](discrete-logarithms/README.md)

Choose by group. The binary-field package contains a [guide in English](discrete-logarithms/binary-logarithms/README.en.md), an alternative [vector-bundle argument](discrete-logarithms/binary-logarithms/paper/bundles/README.md) and Lean developments. Use the elliptic-curve paper for a point expressed in the subgroup of one generator.

### 36–37 · [Computational number theory and lattice algorithms](computational-number-theory/README.md)

Start with the lattice paper for exact lattice counts and the monograph for convolution, primality and relations among group elements. Check the computational model and cited inputs for each theorem.

### 38 · [Algorithms for ordinal arithmetic](ordinal-arithmetic/README.md)

Here CNF means Cantor normal form. For the expanded output see Sections 2–6. For lengths, symbols, powers and the linear-space tradeoff see Sections 7–9. For dominance and ordered products use Sections 10–12.

## Related topics

[Persistent sequences](../persistent-sequences/README.md) · [Unknot recognition](../unknot-recognition/README.md) · [Combinatorics of ordinal expressions](../combinatorics-and-probability/ordinal-expressions/README.md) · [X-ray tomography of knots and links](../geometry/tomography/README.md) · [Spectra of oriented Cayley graphs](../combinatorics-and-probability/cayley-graphs/README.md) · [Probability and statistical information](../combinatorics-and-probability/probability/README.md)
