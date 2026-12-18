# Frontier research library

Browse **985 research directories** across **11 subjects** and **158 topics**. Each topic guide describes the problems and links to the manuscripts, source files and supporting material.

Find an original ZIP, folder or PDF by name in the **[archive registry](REGISTRY.md)**. It lists versions in order of modification within each topic. For the complete timeline, use the [chronological TSV](archives.tsv).

For papers supplied together, see the [bundle directory](source-manifests/bundles/README.md) or [paper-to-source index](source-manifests/bundle-papers.tsv). A single arrival can supply papers in several subjects. [Studies written in the library](source-manifests/native-papers.tsv) have their own index.

For Dirichlet L-functions, use the [section finder](number-theory/analytic/dirichlet-grh/README.md) to jump to an argument, check its hypotheses or locate a source report.

## Results and proof checks

The [illustrated overview](research-overview.pdf) introduces problems from ten subjects through worked examples. Each chapter explains the question, the idea behind the proof and where its conclusions apply. The [paper directory](research-overview.pdf#page=43) links to the PDF, editable source and guide for each of 593 packages in 116 topics. Open the overview in the checkout to follow its relative links. [LaTeX source](research-overview.tex) · [Finite checks](review_checks.py)

| Subject review | Where to start | Survey |
| --- | --- | --- |
| [Combinatorics and probability](combinatorics-and-probability/REVIEW.md) | Element frequencies in union-closed families through twenty billion sets | [p. 2](research-overview.pdf#page=2) |
| [Number theory](number-theory/REVIEW.md) | Distinct roots versus multiplicity and ties in prime splitting | [p. 5](research-overview.pdf#page=5) |
| [Ramsey theory](ramsey-theory/REVIEW.md) | Equal gcds under simultaneous colorings and thresholds on rotation orbits | [p. 8](research-overview.pdf#page=8) |
| [Geometry beyond tetrahedra](geometry/REVIEW.md) | Hilbert–Schmidt enclosure for general derivative moduli | [p. 11](research-overview.pdf#page=11) |
| [Analysis](analysis/REVIEW.md) | Signs of Bailey minors and a certified Barnes approximation | [p. 14](research-overview.pdf#page=14) |
| [Physics](physics/REVIEW.md) | Conditional boundary values of partition functions and mixer calibration | [p. 17](research-overview.pdf#page=17) |
| [Logic and algebra](logic-and-algebra/REVIEW.md) | Initial segments, growth orders and interpolation | [p. 19](research-overview.pdf#page=19) |
| [Surreal numbers and omnific integers](surreal-numbers/REVIEW.md) | Ramsey triangles, omnific progressions and evaluation of Hahn series | [p. 21](research-overview.pdf#page=21) |
| [Persistent sequences](persistent-sequences/REVIEW.md) | Mean lookup cost after balanced joins | [p. 30](research-overview.pdf#page=30) |
| [Unknot recognition](unknot-recognition/REVIEW.md) | Exact and approximate checkpoint scheduling | [p. 33](research-overview.pdf#page=33) |

See [comparisons across subjects](research-overview.pdf#page=36) for divisor laws, random spectra and knot tomography. [Three further examples](research-overview.pdf#page=39) cover periodic walks, Gaussian partitions and integer sequences. The [verification notes](research-overview.pdf#page=42) distinguish proof arguments, finite checks and external assumptions. [Complexity theory](complexity-theory/complexity-overview.pdf) and [tetrahedra](geometry/tetrahedra/tetrahedra-overview.pdf) have separate surveys.

## Browse by problem

### [Complexity theory and algorithms](complexity-theory/README.md) · 332 packages · 334 indexed papers · 363 studies

Running time, circuit size, space, reductions and exact algorithms. [Theorem overview](complexity-theory/complexity-overview.pdf) · [LaTeX source](complexity-theory/complexity-overview.tex)

The [subject guide](complexity-theory/README.md) groups the 41 topics into eight areas. Follow an area for reading advice or a topic for the individual papers. [Part VIII](complexity-theory/complexity-overview.pdf#page=177) connects gated attention and statistical learning with matrix methods for differential operators, polynomial bases and structured systems. See the [proofs and checks for studies 361–363](complexity-theory/README.md#corrections-for-studies-361363).

- **[Computation and information](complexity-theory/computation-and-information/README.md)** · [Boolean and arithmetic circuits](complexity-theory/computation-and-information/circuits/README.md) · [Counting and lower bounds for dense circuits](complexity-theory/computation-and-information/cnf-counting/README.md) · [Automata, search and proof systems](complexity-theory/computation-and-information/models-and-reductions/README.md) · [Sign-rank of projective incidence](complexity-theory/computation-and-information/sign-rank/README.md) · [Queries, testing and Boolean degree](complexity-theory/computation-and-information/query-complexity/README.md) · [Channel inference and population recovery](complexity-theory/computation-and-information/population-recovery/README.md)
- **[Algebra and transforms](complexity-theory/algebra-and-transforms/README.md)** · [Computational number theory and lattice algorithms](complexity-theory/algebra-and-transforms/computational-number-theory/README.md) · [Discrete logarithms](complexity-theory/algebra-and-transforms/discrete-logarithms/README.md) · [Algorithms for ordinal arithmetic](complexity-theory/algebra-and-transforms/ordinal-arithmetic/README.md) · [Fourier algorithms and convolution](complexity-theory/algebra-and-transforms/fourier-algorithms/README.md) · [Algebra multiplication and quivers](complexity-theory/algebra-and-transforms/algebra-multiplication/README.md) · [Quantum simulation and observables](complexity-theory/algebra-and-transforms/quantum-computation/README.md)
- **[Matrix algorithms and functions](complexity-theory/matrices/README.md)** · [Rectangular products and graph speedups](complexity-theory/matrices/matrix-algorithms/README.md) · [Product correction, chains and powering](complexity-theory/matrices/matrix-products/README.md) · [Graph structure and matrix algorithms](complexity-theory/matrices/graph-matrices/README.md) · [Spectral invariants and matrix functions](complexity-theory/matrices/matrix-functions/README.md) · [Sparse and structured linear algebra](complexity-theory/matrices/sparse-matrix-functions/README.md)
- **[Tensor rank and conversion](complexity-theory/tensors/README.md)** · [Tensors, matrices and data movement](complexity-theory/tensors/rank-and-data-movement/README.md) · [Tensor network contraction](complexity-theory/tensors/networks/README.md) · [Graph tensors and shared resources](complexity-theory/tensors/graph-tensors/README.md) · [Tensor conversion rates and decision problems](complexity-theory/tensors/conversion/README.md) · [Coarsening and tensor spectra](complexity-theory/tensors/coarsening/README.md) · [Tensor crossings and partial-transpose rank](complexity-theory/tensors/tensor-crossings/README.md)
- **[Exact and approximate counting](complexity-theory/counting/README.md)** · [SAT, Max-SAT and circuit counting](complexity-theory/counting/sat/README.md) · [Projected counting and sampling](complexity-theory/counting/projected-counting/README.md) · [Graph algorithms and exact counting](complexity-theory/counting/graph-algorithms/README.md) · [Permanents and Hamiltonian sums](complexity-theory/counting/permanents/README.md) · [Integer constraints, flows and matroids](complexity-theory/counting/integer-counting/README.md) · [Partition functions and interaction rank](complexity-theory/counting/partition-functions/README.md)
- **[Subexponential SAT and exact contraction](complexity-theory/subexponential-sat/README.md)** · [SAT algorithms, density and exponent barriers](complexity-theory/subexponential-sat/sat-algorithms/README.md) · [Recovery precision and collision packing](complexity-theory/subexponential-sat/precision-and-packing/README.md) · [Cauchy modes and exact kernel algorithms](complexity-theory/subexponential-sat/cauchy-kernels/README.md) · [Adaptive schedules and contraction trees](complexity-theory/subexponential-sat/adaptive-contraction/README.md) · [Affine geometry and support certificates](complexity-theory/subexponential-sat/affine-plans/README.md) · [Rectangular products and degree-sensitive contraction](complexity-theory/subexponential-sat/rectangular-contraction/README.md)
- **[Hardness and exact inference](complexity-theory/hardness-and-inference/README.md)** · [Matching and spanning tree hardness](complexity-theory/hardness-and-inference/matching-hardness/README.md) · [Expected determinants and independence](complexity-theory/hardness-and-inference/expected-determinants/README.md) · [Gaussian, optical and local inference](complexity-theory/hardness-and-inference/inference-hardness/README.md) · [Spin systems and local observables](complexity-theory/hardness-and-inference/spin-models/README.md)
- **[Games and optimization](complexity-theory/games-and-optimization/README.md)** · [Equilibria and stochastic games](complexity-theory/games-and-optimization/games/README.md) · [Integer, convex and semidefinite optimization](complexity-theory/games-and-optimization/optimization/README.md)

### [Persistent sequences](persistent-sequences/README.md) · 3 packages

Cutting and joining persistent sequences, updating their ends, sorting a slice and querying ranks across versions.

[SliceJoin and constant-time sequence cuts](persistent-sequences/slicejoin/README.md) · [TideSeq and persistent sequence updates](persistent-sequences/tideseq/README.md) · [Persistent sorting and range statistics](persistent-sequences/ranksort/README.md)

### [Unknot recognition](unknot-recognition/README.md) · 4 packages

Algorithms for recognizing the unknot from a diagram, with implementations, example knots and verification records.

[Compiling knot diagrams into real equations](unknot-recognition/unknot_detection/README.md) · [Unknot recognition by counting open resolutions](unknot-recognition/unknot_trees/README.md) · [Short products and unknot recognition](unknot-recognition/unknot_width/README.md) · [Balanced underpass blocks for unknot recognition](unknot-recognition/unknot_balanced_blocks/README.md)

### [Number theory](number-theory/README.md) · 201 packages

Start with zeros and primes for analytic questions, with local fields for p-adic root counts, or with singular moduli for sparse relations among powers. Separate guides cover number fields, Diophantine geometry, elliptic ranks, divisor laws, periods and the digits of π. For [OEIS A198683](number-theory/periods/a198683-schanuel/README.md), see the count of distinct values of complex power towers.

- **Zeros, primes and L-functions** · [Analytic number theory and L-functions](number-theory/analytic/README.md)
- **Fields, valuations and complex multiplication** · [Quadratic forms and number fields](number-theory/number-fields/README.md) · [Local fields and p-adic polynomials](number-theory/local-fields/README.md) · [Singular moduli and sparse relations](number-theory/singular-moduli/README.md)
- **Solutions and distributions** · [Diophantine geometry](number-theory/diophantine-geometry/README.md) · [Elliptic ranks over multiquadratic fields and quadratic twists](number-theory/elliptic-ranks/README.md) · [Rank fluctuations along random subfield flags](number-theory/rank-fluctuations/README.md) · [Spanning trees and sandpile ranks in graph towers](number-theory/graph-towers/README.md) · [Random divisors and Poisson–Dirichlet limits](number-theory/divisor-laws/README.md) · [Prime progressions, polynomial grids and additive representations](number-theory/prime-patterns/README.md)
- **Constants and foundations** · [Digits of π and Diophantine approximation](number-theory/pi-digits/README.md) · [Periods, transcendence and zeta values](number-theory/periods/README.md) · [The Riemann hypothesis in PRA and iPRA](number-theory/riemann-hypothesis/README.md)

### [Ramsey theory](ramsey-theory/README.md) · 37 packages

Find patterns forced by colorings of integers, graphs and Euclidean configurations. For an existence threshold start with the coloring model. For a count of monochromatic copies start with multiplicity.

- **Colorings and progression avoidance** · [Arithmetic progressions and sparse Ramsey theory](ramsey-theory/arithmetic-ramsey/README.md) · [Canonical equal-GCD tuples and sunflower capacity](ramsey-theory/equal-gcd-ramsey/README.md) · [Geometric-progression avoidance over finite rings](ramsey-theory/progression-free-polynomials/README.md)
- **Graphs and densities** · [Off-diagonal Ramsey numbers and clique constraints](ramsey-theory/graph-ramsey/README.md) · [Ramsey multiplicity and Sidorenko inequalities](ramsey-theory/ramsey-multiplicity/README.md)
- **Point configurations** · [Euclidean and fractal Ramsey theory](ramsey-theory/euclidean/README.md)

### [Combinatorics and probability](combinatorics-and-probability/README.md) · 127 packages

Browse graphs, codes, finite vector spaces and random structures. For a statistical problem, choose the observed data and the type of recovery or test. Coloring questions have a separate Ramsey guide.

- **Discrete structure and enumeration** · [Union-closed families and Frankl’s conjecture](combinatorics-and-probability/union-closed-families/README.md) · [Hamming weights and conditional variance on the Boolean cube](combinatorics-and-probability/boolean-cube/README.md) · [Equitable partitions and singular values of bipartite graphs](combinatorics-and-probability/spectral-design/README.md) · [Common intersections and stability of subspace arrangements](combinatorics-and-probability/subspace-arrangements/README.md) · [Spectra and walks on Cayley graphs](combinatorics-and-probability/cayley-graphs/README.md) · [Combinatorial coefficient calculus](combinatorics-and-probability/coefficient-calculus/README.md) · [Combinatorics of ordinal expressions](combinatorics-and-probability/ordinal-expressions/README.md) · [Universal integer and rational sequences](combinatorics-and-probability/universal-sequences/README.md)
- **Finite groups, matrices and codes** · [Rank and nullity laws over finite fields](combinatorics-and-probability/matrix-rank-laws/README.md) · [Schur powers, interpolation and code distance](combinatorics-and-probability/schur-products/README.md) · [Testing dependence in symplectic graph observations](combinatorics-and-probability/symplectic-observations/README.md) · [Spanning by translates and cyclic coverings](combinatorics-and-probability/translate-selection/README.md) · [Extremal sums of complex Hadamard networks](combinatorics-and-probability/hadamard-networks/README.md) · [Smith torsion of bipartite cacti](combinatorics-and-probability/cactus-torsion/README.md)
- **Probability and inference** · [Probability and statistical information](combinatorics-and-probability/probability/README.md) · [Information inequalities and experimental design](combinatorics-and-probability/statistical-information/README.md) · [Integer mixtures and causal discovery](combinatorics-and-probability/integer-unmixing/README.md) · [Gaussian partitions and noise stability](combinatorics-and-probability/gaussian-partitions/README.md) · [Broadcasting and reconstruction on trees](combinatorics-and-probability/tree-reconstruction/README.md) · [Ising models and sampling barriers](combinatorics-and-probability/spin-systems/README.md) · [Random sets, spectral samples and matrix rank](combinatorics-and-probability/random-structures/README.md)

### [Geometry and topology](geometry/README.md) · 84 packages

Choose the geometric constraint or invariant, from volume, rigid motion and X-rays to algebraic cycles, convex stability, torus isoperimetry and the dimensions of projections.

- **Convex geometry and motion** · [Minimum-volume enclosing tetrahedra](geometry/tetrahedra/README.md) ([overview](geometry/tetrahedra/tetrahedra-overview.pdf), [TeX](geometry/tetrahedra/tetrahedra-overview.tex), [Lean enclosure bounds](geometry/tetrahedra/Lean/README.md), [MathWorld problem statement](https://mathworld.wolfram.com/TetrahedronCircumscribing.html)) · [Enclosing 4-simplices, prisms and cones](geometry/tetrahedra/README.md#four-dimensional-extension) · [Enclosing 5-simplices](geometry/tetrahedra/README.md#five-dimensional-extension) · [Shortest paths and rigid motion](geometry/convex-bodies/README.md) · [Convex duality, entropy and Minkowski stability](geometry/convex-duality/README.md) · [Ellipsoid enclosure of curves and surfaces](geometry/ellipsoid-enclosure/README.md) · [Isoperimetric phase transitions on the cubic torus](geometry/torus-isoperimetry/README.md)
- **Incidence, maps and invariants** · [Chow groups and abelian varieties over finite fields](geometry/algebraic-cycles/README.md) · [Dissections and color patterns](geometry/discrete-geometry/README.md) · [X-ray tomography of knots and links](geometry/tomography/README.md) · [Maps, paths and planar dust](geometry/maps-and-paths/README.md) · [Projection dimensions of self-similar measures](geometry/fractal-projections/README.md)
- **Lattices and integral geometry** · [Ehrhart numerators and fractional matchings](geometry/lattice-polytopes/README.md) · [Integral Gram determinant minima](geometry/gram-extrema/README.md)

### [Analysis and special functions](analysis/README.md) · 68 packages

Find analytic identities, special functions, approximation, transport and dynamical systems. For Fourier gaps, choose between the length of a zero-free interval and the smallest support of a measure that cancels specified frequencies.

- **Frequencies, moments and cancellation** · [Zero-free intervals of trigonometric polynomials](analysis/power-frequency-gaps/README.md) · [Positive filters with prescribed transform zeros](analysis/positive-filters/README.md) · [Fourier zeros and minimal support radii](analysis/fourier-support/README.md) · [Spectral endpoints from sparse moments](analysis/spectral-moments/README.md) · [Laplace cancellation on short windows](analysis/cutoff-windows/README.md)
- **Functions and approximation** · [Certified sampling of the Barnes G derivative](analysis/barnes-sampling/README.md) · [Fabius and Rvachev functions](analysis/fabius-rvachev/README.md) · [Lerch zeros and polylogarithms](analysis/lerch-polylogarithms/README.md) · [q-series, q-products and partitions](analysis/q-series/README.md) · [Infinite series and universal sampling](analysis/series-and-sampling/README.md) · [Gamma asymptotics and sinc integrals](analysis/special-function-identities/README.md) · [Lorentz degree and coefficient positivity](analysis/lorentz-degree/README.md)
- **Operators, measures and dynamics** · [Numerical ranges and perturbation trace formulas](analysis/numerical-range/README.md) · [Regularity of optimal transport](analysis/optimal-transport/README.md) · [Rational and integral periodic orbits](analysis/rational-dynamics/README.md) · [Geometric sequences in small periodic sets](analysis/geometric-patterns/README.md)

### [Logic, order and algebra](logic-and-algebra/README.md) · 13 packages

Compare formal systems, computability and order with the algebraic structures used to encode them. For group representations and factorization lattices use the algebra topics below.

- **Logic and computation** · [Set theory, computability and linear orders](logic-and-algebra/foundations/README.md) · [Eventual domination and hyperoperators](logic-and-algebra/growth-orders/README.md) · [Diophantine encodings of computation](logic-and-algebra/diophantine-computability/README.md)
- **Algebraic structures** · [Rational representations and direct finiteness of group algebras](logic-and-algebra/group-representations/README.md) · [Factorization lattices of fields and covers](logic-and-algebra/factorization-lattices/README.md)

### [Surreal numbers, surcomplex numbers and omnific integers](surreal-numbers/README.md) · 86 packages

For omnific arithmetic, see [infinite intersections, syzygies and unipotent factorizations](surreal-numbers/omnific-integers/omnific_divisors_syzygies/README.md) and [sums of squares](surreal-numbers/omnific-integers/omnific_squares/README.md). The [finite-support sequel](surreal-numbers/omnific-integers/square-lengths/README.md) gives sharp lengths and a two-square test. The [bivariate power substitution paper](surreal-numbers/omnific-integers/power-substitutions/README.md) uses simultaneous approximation to narrow the remaining cases to polynomials with monomial restrictions in two or more directions. The [worked examples](research-overview.pdf#page=24) explain why four squares no longer suffice. For distance rigidity and near-isometries, see [distance geometry](surreal-numbers/distance-geometry/README.md). For Ramsey theory see [triangles in growing dimension](surreal-numbers/distance-geometry/ramsey-triangles/README.md), [several scales in fixed dimension](surreal-numbers/distance-geometry/ramsey-scales/README.md) and [progressions on monomials](surreal-numbers/omnific-integers/monomial-patterns/README.md).

The [review of all 69 reports](surreal-numbers/SurrealNumbers/docs/RESULTS.md) compares the hypotheses, links the proofs and identifies the results with wider scope. Two worked examples explain why a tiny coin bias can prevent an infinite path law and when linearized errors in moment reconstruction are exact.

The [SurrealNumbers project](surreal-numbers/SurrealNumbers/README.md) includes a [catalogue of 69 reports](surreal-numbers/SurrealNumbers/docs/manifest.pdf), a [Lean library](surreal-numbers/SurrealNumbers/Surreal/README.md) and a [ledger of formalized statements](surreal-numbers/SurrealNumbers/docs/FORMALIZATION.md).

[Surreal numbers and omnific arithmetic](surreal-numbers/SurrealNumbers/docs/surreal/README.md) · [Surcomplex analysis, geometry and algebra](surreal-numbers/SurrealNumbers/docs/surcomplex/README.md) · [Surquaternion algebra and geometry](surreal-numbers/SurrealNumbers/docs/surquaternions/README.md) · [Surreal scales in physics](surreal-numbers/SurrealNumbers/docs/physics/README.md) · [Foundations and computation with surreals](surreal-numbers/SurrealNumbers/docs/foundations-and-computation/README.md)

[Omnific integers and Hahn series](surreal-numbers/omnific-integers/README.md) · [Surreal and surcomplex distance geometry](surreal-numbers/distance-geometry/README.md)

### [Physics](physics/README.md) · 30 packages

Choose the physical observable. Gibbs traces, equilibrium and temperature thresholds belong with thermodynamics. For topological indices, gaps, kinetic energy or information transport, use the quantum sections.

- **Equilibrium and quantum systems** · [Computability of Gibbs traces and thermal thresholds](physics/computable-thermodynamics/README.md) · [Spectral gaps and ground-state computability](physics/quantum-spectra/README.md) · [Fermionic kinetic energy and matrix currents](physics/fermionic-currents/README.md) · [Quantum correlations and bosonic channels](physics/quantum-information/README.md) · [Quantum codes from quadratic residues](physics/prime-quantum-codes/README.md)
- **Dynamics and gravitation** · [Computability of particle averages in fluid flows](physics/fluid-dynamics/README.md) · [Newtonian dynamics and gravitational fields](physics/classical-mechanics/README.md) · [Null-cone quantum gravity](physics/null-cone-gravity/README.md)

## When a term has several meanings

| Looking for | Where to start |
| --- | --- |
| CNF | [Boolean formulas](complexity-theory/counting/sat/README.md) or [Cantor normal forms below ε₀](complexity-theory/algebra-and-transforms/ordinal-arithmetic/README.md) |
| Subexponential SAT | [Compare the algorithms and time–space bounds](complexity-theory/subexponential-sat/README.md), [the independent 3-SAT paper](complexity-theory/subexponential-sat/sat-algorithms/claude-2o-n-3sat/eth.pdf), [incidence blocks](complexity-theory/counting/sat/subexponential_sat/subexponential_sat.pdf) or [balanced rectangular grids](complexity-theory/subexponential-sat/adaptive-contraction/balanced_grids/balanced_grids.pdf) |
| Counting | [Satisfying assignments](complexity-theory/counting/sat/README.md), [distinct projected outputs](complexity-theory/counting/projected-counting/README.md), [graph objects](complexity-theory/counting/graph-algorithms/README.md) or [equal ordinal expressions](combinatorics-and-probability/ordinal-expressions/README.md) |
| Fourier transforms | [Cost of computing transforms](complexity-theory/algebra-and-transforms/fourier-algorithms/README.md), [analytic decay and peaks](analysis/fabius-rvachev/README.md) or [finite field spectra](combinatorics-and-probability/cayley-graphs/README.md) |
| Knots | [Recognition from diagrams](unknot-recognition/README.md) or [indistinguishability from X-rays](geometry/tomography/README.md) |
| π | [Digits, bases, continued fractions and normality](number-theory/pi-digits/README.md) or [the reciprocal of π as a period](number-theory/periods/README.md) |
| Rank | [Elliptic ranks over multiquadratic fields and quadratic twists](number-theory/elliptic-ranks/README.md) · [Tensor crossings and partial-transpose rank](complexity-theory/tensors/tensor-crossings/README.md) · [Product correction, chains and powering](complexity-theory/matrices/matrix-products/README.md) · [Random sets, spectral samples and matrix rank](combinatorics-and-probability/random-structures/README.md) |
| Ramsey | [Arithmetic progressions and sparse Ramsey theory](ramsey-theory/arithmetic-ramsey/README.md) · [Off-diagonal Ramsey numbers and clique constraints](ramsey-theory/graph-ramsey/README.md) · [Euclidean and fractal Ramsey theory](ramsey-theory/euclidean/README.md) |
| Recovery | [Broadcasting and reconstruction on trees](combinatorics-and-probability/tree-reconstruction/README.md) · [Integer mixtures and causal discovery](combinatorics-and-probability/integer-unmixing/README.md) · [Channel inference and population recovery](complexity-theory/computation-and-information/population-recovery/README.md) |
| Zeros | [Detecting zeta zeros through primes and subfields](number-theory/analytic/zeta-detection/README.md) · [Theta signs and central derivative matrices](number-theory/analytic/theta-inertia/README.md) · [Fourier zeros and minimal support radii](analysis/fourier-support/README.md) · [Geometric roots of sparse p-adic polynomials](number-theory/local-fields/padic-geometric-roots/README.md) |
| Support | [Sparse annihilators of singular moduli](number-theory/singular-moduli/sparse-relations/README.md) · [Positive filters with prescribed transform zeros](analysis/positive-filters/README.md) · [Fourier zeros and minimal support radii](analysis/fourier-support/README.md) |
| Lean | [PRA and iPRA proof audits](number-theory/riemann-hypothesis/README.md) or [binary discrete logarithms in English](complexity-theory/algebra-and-transforms/discrete-logarithms/binary-logarithms/README.en.md) |

## Using the collection

Each paper lives with the proofs, code and figures for its research question. The source index connects papers from one delivery to their common material. Open the topic guide to pick a paper or its README for details about dependencies and verification. The [elliptic curve discrete logarithm study](complexity-theory/algebra-and-transforms/discrete-logarithms/hexagon-source/README.md) is distributed as LaTeX source only.

Topic pages suggest a reading order. Registry dates come from the supplied ZIPs, folders or PDF files. For unpacked sources use the [source manifests](source-manifests/README.md) to look up the nested Git paths and member times. A reading copy may draw on more than one source. The registry tracks each original separately.

Reports supplied as standalone PDFs have a separate editable source ending in `_reconstructed.tex`. These reconstructions focus on the mathematical content and omit chat prompts and unrelated page furniture. The original exports are preserved alongside them.

The original ZIPs, folders and PDFs are preserved in Git under the source tags in [archives.tsv](archives.tsv). The initial tag is `original-archives`. For later batches, prefix the original relative path with `incoming/` in the restore command. To recover one ZIP, first check that its filename is unused, then run this from the repository root with the appropriate tag and name.

```powershell
git restore --source=original-archives --worktree -- "tetrahedral_four_sections (1).zip"
```

See [incoming](incoming/README.md) and [AGENTS.md](AGENTS.md) for how to add and verify new reports.
