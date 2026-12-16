# Complexity theory and algorithms

[Library](../README.md) · [Source archive dates](../REGISTRY.md) · [Overview PDF](complexity-overview.pdf) · [Overview LaTeX source](complexity-overview.tex)

The overview covers **38 main papers in 37 packages** and a vector-bundle supplement. Each numbered entry links to a manuscript and identifies its hypotheses. Part IV traces the external inputs from OpenAI, Anthropic and Hexagon. The statements are research claims. The [finite checks](research_checks.py) verify selected identities and boundary cases, including the interval for the binary wreath exponent.

## Choose a problem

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
