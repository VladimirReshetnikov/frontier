# Complexity theory and algorithms

[Library](../README.md) · [Archive registry](../REGISTRY.md)

Start here for running time, circuit size, space, communication and reductions. For a counting problem, first identify what is counted and whether different witnesses for one solution are distinct.

## Theorem overview

[Read the overview](complexity-overview.pdf) · [Edit the LaTeX source](complexity-overview.tex)

Compare the main results of 45 manuscripts in 43 packages across the ten topics below. The overview identifies the computational models, hypotheses and imported bounds behind the results. It reports the authors’ claims without independently verifying the proofs. Each entry links to the corresponding manuscript.

**Part IV, pages 28–34**, traces the external results from OpenAI, Anthropic and Hexagon to the papers that use them. See the [correction to study 36](models-and-reductions/tfnp_equilibria_oracle_lp/CORRECTION.md) for the revised equilibrium selection result, proof and tests.

## Choose a problem

### [Boolean and arithmetic circuits](circuits/README.md) (5)

How many gates does a computation need? The first pair connects integer multiplication and shifting to routing. The other papers study grid sums, Ising partition functions and polynomial families.

### [Tensors, matrices and data movement](tensors/README.md) (6)

Look here for contraction exponents, tensor rank, structured transforms and the cost of linear algebra. For transfers between memory levels, start with the paper on communication costs.

### [Fourier algorithms and convolution](fourier-algorithms/README.md) (5)

The problem here is the cost of computing a transform. Start with the finite group papers for representation-theoretic methods, or the arbitrary-field paper for circuit depth. Two packages pair a group FFT paper with a paper on batches.

### [SAT, Max-SAT and circuit counting](sat/README.md) (6)

Find algorithms for Boolean satisfiability and counting assignments here. Follow the cycle papers for sparse incidence graphs, the per-literal work for unrestricted clause width, and the last two papers for related constraints.

### [Projected counting and sampling](projected-counting/README.md) (3)

Many witnesses can represent the same output. These reports study how to count distinct outputs, recover the distribution of their multiplicities, or sample outputs uniformly.

### [Graph algorithms and exact counting](graph-algorithms/README.md) (7)

For vertex deletions, choose the class that should remain after deletion. For paths or tours, distinguish finding a long path from summing weights or listing distinct costs.

### [Automata, search and proof systems](models-and-reductions/README.md) (4)

These problems compare computational models and the information available to an algorithm or verifier. The two sum-check notes examine different quantum circuits and have nearly identical filenames.

### [Discrete logarithms](discrete-logarithms/README.md) (2)

Choose by the underlying group. The binary-field package includes an English guide and extensive Lean sources. The elliptic curve manuscript is supplied as LaTeX sections with main.tex as the entry point.

### [Algorithms for ordinal arithmetic](ordinal-arithmetic/README.md) (3)

Here CNF means Cantor normal form. Compare the two treatments of encoding and access costs below ε₀, then follow fast multiplication for batched operations. The related combinatorics papers count equivalent expressions.

### [Computational number theory and lattice algorithms](computational-number-theory/README.md) (2)

Use the lattice paper for exact sums over rational polytopes. The monograph connects algebraic complexity, discrete logarithms and arithmetic groups. Consult its stated assumptions and external results before using any claimed running times.

## Related topics

[Persistent sequences](../persistent-sequences/README.md) · [Unknot recognition](../unknot-recognition/README.md) · [Combinatorics of ordinal expressions](../combinatorics-and-probability/ordinal-expressions/README.md) · [X-ray tomography of knots and links](../geometry/tomography/README.md) · [Spectra of oriented Cayley graphs](../combinatorics-and-probability/cayley-graphs/README.md) · [Probability and statistical information](../combinatorics-and-probability/probability/README.md)
