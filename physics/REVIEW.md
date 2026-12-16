# Physics results and their limits

[Physics guide](README.md) · [Exact finite checks](review_checks.py) · [Source registry](../REGISTRY.md)

This comparison covers the eight topics and thirty packages. It compares the hypotheses and outputs of related papers. It gives proofs or replayable checks for selected claims. It does not independently establish the imported Diophantine, entropy, spectral or analytic inequalities. In particular a conditional construction remains conditional even when its finite example checks out.

## When does knowing every energy level suffice?

In the [oscillator collection](computable-thermodynamics/README.md), distinguish the set of energies, its multiplicity function, a computable list of eigenvectors, the convergence boundary, and the value at that boundary. All five matter. Write $Z(b)=\sum_n\mu_n e^{-bn}$, with natural logarithms.

| Question | Which result to use |
|---|---|
| Can a degree-five oscillator have a halting-complete Gibbs probability at every positive computable inverse temperature? | The [local construction](computable-thermodynamics/noncomputable_thermal_equilibrium/README.md) keeps each interaction on at most four modes and studies confinement. The [quintic degree theorem](computable-thermodynamics/polynomial_gibbs_trace_2026-11-30/README.md) treats arbitrary c.e. degrees, the exact gap shift from an occupation penalty, and divergent occupation moments. The [homogeneous selector](computable-thermodynamics/turing_complete_bosonic_thermodynamics_2026-11-30/README.md) additionally addresses ground-energy undecidability in a separate construction. |
| Do the lower degrees replace the earlier proofs? | They improve the degree needed for the basic encoding. The [degree-six sum of squares](computable-thermodynamics/gapped_polynomial_thermodynamics_2026-11-30/README.md) protects a prescribed spectral prefix and analyzes perturbations. The [degree-seven result](computable-thermodynamics/thermal-degrees/README.md) gives an independent construction with bounded computable diagonal perturbations. A shared realization of c.e. degrees does not imply that a perturbation theorem transfers to another family. |
| Can a critical inverse temperature have second-jump degree with computable spectral data? | Yes, under the common single-fold Diophantine premise. Read [the threshold paper](computable-thermodynamics/hagedorn_threshold_research/README.md) for the decision problems, both endpoint behaviors and robustness, then [programmable temperatures](computable-thermodynamics/programmable_hagedorn_temperatures/README.md) for a transfer from arbitrary computable degeneracies, the exact attainable boundary values and the moment criterion. |
| What happens away from real trace values? | [Complex-temperature singularities](computable-thermodynamics/complex_temperature_singularities/README.md) prescribe sets on the critical circle. Even effective real moments there need not decide analytic continuation. The [moment transition](computable-thermodynamics/thermal_moment_transition/README.md) concerns an unbounded occupation operator in a computable Gibbs state. Its order-$k$ threshold is $k\log 2$. |

**Two apparent conflicts have precise resolutions.** The second-jump paper uses weights $2^{-tn}$, so its threshold $t$ corresponds to $b=t\log 2$. A positive finite threshold admitting convergence must be left-c.e. When it is left-c.e., both convergence and divergence occur in different instances. For divergence, round increasing lower guesses **up** on every dyadic grid and emit each changed value. The final record at every precision reaches the true exponent, even if convergence of the guesses is arbitrarily slow. This answers the divergent-endpoint question for the programmable family as well.

For computable multiplicities, a finite trace at every positive inverse temperature makes each individual value computable at computable temperatures. Choose $0<r<b$ and a finite constant $C$ with $\mu_n\le C e^{rn}$, then use a geometric tail. The constant need not be computably obtainable uniformly in the instance. The all-temperature c.e. encodings leave the multiplicities potentially noncomputable. A polynomial bound on the number of states does not list their locations.

### A sharp boundary-value test

[Theorem 6.1 and Corollary 6.2](computable-thermodynamics/programmable_hagedorn_temperatures/paper.pdf#page=10) fix any **computable** $b>0$. With full distinct spectrum starting at zero, computable spectral lists, critical parameter $b$ and an adjustable integer penalty multiplier, the possible finite trace values under the single-fold premise are exactly

$$
\{z\text{ left-c.e.}\mid z>(1-e^{-b})^{-1}\}.
$$

The lower endpoint would have one state per level and hence critical parameter zero. To approach it, raise the penalty on invalid states. Their contribution has a computable bound independent of the program, and its exact value is computable from the program index without running that program. A sparse budget for a critical baseline forces the growth exponent. At each stage a rational approximation followed by a downward integer rounding fills the remaining prescribed weight to within $2e^{-(n+1)b}$ of the current lower guess. A fixed-point construction includes the program's own background in that calculation. The degree bound is on occupations, with the program index and the penalty multiplier external.

## Three spectral decision problems

- [Relaxation](quantum-spectra/arithmetically_universal_relaxation_spectra/README.md) fixes the stationary distribution. Under the single-fold premise the rank strictly between 0 and $1/25$ is $2|W_e|$. A common ground state can coexist with a $\Sigma^0_2$-complete gap question.
- [Chern classification](quantum-spectra/chern_computability/README.md) fixes the gap at one everywhere. The varying object is the ground-state line over a torus, with limit-computable binary invariants under the stated representation assumptions.
- [Rational product states](quantum-spectra/rational_product_ground_states/README.md) impose an arithmetic restriction on witnesses. Under the rational Hilbert-tenth premise, a real product solution over $\mathbb Q(\sqrt2)$, local solutions and small rational errors can coexist with undecidability of exact rational feasibility. A density operator with rational entries need not factor over rational vectors.

## Currents and the geometry of the kinetic cost

The [line inequality](fermionic-currents/nonabelian-spin-currents/README.md) assumes the matrix Lieb–Thirring input. A circle adds a global compatibility condition. At mass at most one per internal channel, the [holonomy formula](fermionic-currents/holonomy-energy/README.md) splits the answer into density gradient, current cost and a holonomy penalty screened by a density zero. On a higher-dimensional torus, the [Clifford calculation](fermionic-currents/clifford-currents/README.md) measures the effect of noncommuting currents through the sum $S$ of absolute amplitudes. For occupations at most one it is exact at integral $S$ and on $0\le S\le1$. The [continuum comparison](fermionic-currents/matrix-current-continuum/README.md) treats arbitrary constant matrices, bounding the lattice-minus-continuum energy between $-dN/12$ and $dN/4$. An additive comparison alone would lose the shell information in the Clifford problem.

## Information and quantum channels

The [copy-cost paper](quantum-information/quantum_decorrelation_2026-11-28/README.md) treats routing preserving individual marginals. The [biased donor paper](quantum-information/biased-recombination/README.md) follows the entropy profile near $\log n/H(p)$ and two further windows. The [rare-branch example](quantum-information/quantum_recombination_phase_transition/README.md) separates that profile from the persistence of genuine multipartite entanglement. Equal total correlation need not give equal behavior across cuts.

The [qubit bath paper](quantum-information/correlated-baths/README.md) assumes the stated additive capacity result. Budget $\Delta_n=o(n)$ and positive $\limsup\Delta_n/n$ have different worst-case capacities. Pure prescribed marginals at the endpoints force product baths. The [passive optical network](quantum-information/minimax_bosonic_networks_2026-12-01/README.md) instead assumes independent input ports and the finite-energy entropy photon-number inequality. Correlation forced by mixing can occur for separable output states.

**Calibration.** [Section 7](quantum-information/minimax_bosonic_networks_2026-12-01/minimax_bosonic_networks.pdf#page=10) treats one device tested on all $m$ probes. Squaring a real orthogonal matrix entrywise gives the intensity matrix $B$. If $m>2$ and $4$ does not divide $m$, the squared Frobenius distance to the flat matrix is at least $c_m/m$, with $c_m$ bounded away from zero. For odd $m$ every off-diagonal dot product of rounded sign rows has nonzero numerator. For $m=2\bmod4$, group the rows by parity of the number of negative signs. Pairs in the same group have dot-product numerator of absolute value at least two. Truncating one or two rows and columns of a sign Hadamard matrix and correcting the Gram matrix gives matching order along $m=2^j-1,2^j-2$. This establishes the order of the smallest **aggregate** entropy deficit on those sequences for fixed probe parameters. It leaves the optimal constants open.

The [prime graph code](prime-quantum-codes/prime-graph-states/README.md) separates a finite arithmetic example from an asymptotic theorem conditional on real-character Dirichlet GRH. The 17-prime example has 15 output qubits and two reference qubits. Exactly 16 nonzero graph stabilizers have minimum output support four. The word at position five also acts on both references, certifying a nontrivial logical action and hence distance exactly four.

## Dynamics, fields and null boundaries

[Particle averages](fluid-dynamics/fluid_averages_research/README.md) use a fixed forced flow and vary the rational label. Existence of each zero-or-one time average supplies no effective stopping test. In [finite-time escape](classical-mechanics/inescapable_landscape/README.md), finite volume in an energy band gives no recurrence theorem without a complete flow. The [gravity construction](classical-mechanics/light_gravity_machine/README.md) concerns prescribed analytic closed paths and correctly launched particles. It supplies no general orbital stability claim.

In the [null-cone studies](null-cone-gravity/README.md), the [matter extension](null-cone-gravity/null_cone_gravity_extension/README.md) sets up finite-diamond data. The [flux analysis](null-cone-gravity/null_cone_electric_flux/README.md) imposes charge matching and follows shell histories. The [collapse-clock example](null-cone-gravity/collapse-clocks/README.md) distinguishes branches by transverse expansion. The [causal extension](null-cone-gravity/null_cone_gravity_extension_causal/README.md) separates caustics, clock failure and endpoints, while the [regular-core calculation](null-cone-gravity/regular-core/README.md) uses a specific high-curvature interior. These models have different state variables and assumptions. A controlled interior observable or a finite-boundary amplitude does not establish a general resolution of singularities.

## Replaying the checks

Run `python review_checks.py` from this directory with assertions enabled. The [standalone script](review_checks.py) checks all 131,071 nonzero graph words, nine Hadamard truncations through order 64, 1,080 rational coding steps and thirty dyadic-grid examples. These are exact finite tests. The infinite constructions and conditional transfer theorems require the arguments in the papers.
