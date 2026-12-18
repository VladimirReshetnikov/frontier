# Number theory · results, proof checks and dependencies

[Subject guide](README.md) · [Library](../README.md) · [Source dates](../REGISTRY.md)

To compare two claims, fix the object being counted, the base field, the allowed error and the order of limits. These choices explain why several papers have nearly identical headlines and different conclusions.

| Where to start | Mathematical question |
| --- | --- |
| [Closed disks](#closed-disks-and-prescribed-fields) | When must the support have just one residue class? Can a missing root count be a collision? |
| [Splitting patterns](#collecting-prime-splitting-patterns) | Which labels determine the last observation? What changes if the least weight is tied? |
| [Zeros and observations](#zeros-and-observations) | Which information survives a restriction of the observable or schedule? |
| [Arithmetic of fields](#arithmetic-of-fields) | What does a prime witness, and which zeta hypothesis is needed? |
| [Singular moduli](#singular-moduli) | Which exponents and coefficient fields remain open? |
| [Points and undecidability](#points-and-undecidability) | Which transformations preserve witnesses, local solvability or real geometry? |
| [Ranks and towers](#ranks-and-towers) | How do local choices, the sampled subfields and the statistic affect the law? |
| [Divisors and patterns](#divisors-and-patterns) | What is random, and which parameters grow? |
| [Digits, periods and foundations](#digits-periods-and-foundations) | Which conclusions follow from approximation or conditional comparison principles? |

**Scope of the checks.** The comparison covers all 35 topics. The source scan examined 301 TeX files across 201 input packages, including appendices and shared proof sections. No two entire TeX files had identical bytes. Repeated stretches of mathematical text were used to locate common arguments. The detailed proof work below concerns the closed-disk and prime-splitting theorems. The other comparisons identify differences in claims, methods and dependencies. They give no blanket certification of the manuscripts, their computational records or their external premises. In particular, results using an asserted GRH, Goldfeld, BSD, Diophantine or period theorem retain that premise here.

## Closed disks and prescribed fields

### Two spectra at a single support

The [boundary spectrum](local-fields/padic-geometric-roots/padic-boundary-spectrum/README.md) uses the degree of a normalized reduction. The Newton polygon counts roots **with multiplicity**. Small rational perturbations inside the support preserve that count and permit simple roots, so the maximum for distinct roots is unchanged. The whole set of counts can change.

For example, at $p=2$ on the depth-one disk, consider

$$
(X^2-1)^2(X^2-5)(X^2+7)=X^8-38X^4+72X^2-35.
$$

The three quotient roots lie in $1+4\mathbb Z_2$. Each gives two geometric square roots in the disk. There are six distinct roots, eight with multiplicity. The possible multiplicity counts on this support are $0,2,4,8$.

The [prime-square paper, last section](local-fields/padic-geometric-roots/padic-square-threshold/report.pdf#page=4) gives the exact distinction for every support $a+pQ$ of size $n=p^2$. If the quotient sum is a unit modulo $p$, the simple-root spectrum omits $p(n-1)$ but includes $pn$. Prescribing $n-2$ positive deep roots, one double, imposes only $n-1$ homogeneous rational conditions. Rolle's theorem bounds positive multiplicity by the term count minus one. Thus the support is exact and the remaining deep root is different from every prescribed one. This fills the missing distinct count. For nonunit sum the two spectra already agree.

### Equality through the first jump

For $q=p^b$, $b\ge1$, the [dilation paper](local-fields/padic-geometric-roots/padic-all-boundaries/report.pdf) multiplies the maximum at depth $p/(p-1)$ by $q$ to obtain the maximum at depth $1/(p^{b-1}(p-1))$. Its [converse and small budgets](local-fields/padic-geometric-roots/padic-all-boundaries/report.pdf#page=5) give a sharp support test.

- For $2\le t<p^2$, exactly the $t$-element supports in one residue class modulo $q$ can attain the maximum $q(t-1)$.
- At $t=p^2$ the exponents must have the form $a+qE$ with $\sum E$ nonzero modulo $p$. These and only these supports can attain $qp^2$.
- At $t=p^2+1$ a tiny extra coefficient in a different class gives a mixed extremizer on the plateau.

The key strict inequality compares the weight $k+s_p(k)/(p-1)$ against the interpolation loss incurred by a mixed support. Equality in the weight comparison can survive only with one singleton and $p\mid t-1$. In the previous Taylor coefficient the singleton cannot cancel the uniquely lowest valuation. This proves the strict bound at every level. The [exact checks](local-fields/padic-geometric-roots/padic-all-boundaries/check_rigidity.py) exercise 8,251 supports and the collision above.

The all-level proof contains the two-boundary cases and the binary small-budget table. Its [prime-cube tests](local-fields/padic-geometric-roots/padic-all-boundaries/verify-prime-cube.py) supplement the [larger-range tests](local-fields/padic-geometric-roots/padic-all-boundaries/verify.py). In the [geometric-root guide](local-fields/padic-geometric-roots/README.md), the [first digit jump](local-fields/padic-geometric-roots/padic-closed-boundary/README.md) still supplies a transport argument for *fixed* supports. The [digit scan](local-fields/padic-geometric-roots/padic-exact-digit-scan/README.md), [first failure](local-fields/padic-geometric-roots/padic-first-scalar-failure/README.md) and [short moment window](local-fields/padic-geometric-roots/padic-short-moment-window/README.md) serve different purposes. A scalar upper bound first becomes strict at $p^{p+2}$ for odd primes and 32 for $p=2$. A moment matrix can still compute the maximum there.

For [roots over a specified field](local-fields/padic-split-roots/README.md) the same perturbation does not force splitting. At depth one the [binary maximum](local-fields/padic-split-roots/padic-binary-field/README.md) with four terms is six over $\mathbb Q_2$, against eight geometric roots. This six is a **ground-field maximum**, different from the six distinct geometric roots in the example. The [prime-power windows](local-fields/padic-split-roots/padic-split-window/README.md) extend the large-prime ranges of the [fourth-power construction](local-fields/padic-split-roots/padic-split-fourth/README.md), while [smaller primes and prescribed extensions](local-fields/padic-split-roots/padic-prescribed-field/README.md) require their own hypotheses. The [torsion specialization](local-fields/torsion-specialization/README.md) results optimize one common order for several polynomials. The [height-two derivative law](local-fields/invariant-derivatives/README.md) instead gives the universal divisibility exponent $\lceil pn/(p^2-1)\rceil-1$ for invariant derivatives.

## Collecting prime-splitting patterns

[Prime splitting, recovery and preimage trees](number-fields/prime-splitting/README.md) distinguishes covering an alphabet from identifying a field. For the quartic experiment the one-hit [Gumbel law](number-fields/prime-splitting/prime_splitting_gumbel_research/README.md) precedes two approaches to repeated collection. The [gamma waiting-time proof](number-fields/prime-splitting/repeated_prime_splitting/README.md) controls errors in every fixed positive moment order for $m=O(\log r)$ and treats the large-repetition Gaussian regime. The [process proof](number-fields/prime-splitting/prime_splitting_transition/README.md) couples the rare counts throughout an interval and extends to other finite alphabets. For the unique rarest label with next ratio 3, both give the threshold

$$
m \sim \frac{\log r}{2-\log 3}.
$$

Indeed the gamma upper-tail rate at 3 is $I(3)=3-1-\log 3$. The $r$ one-change words compete with one exceptional word. At the crossover the coarse law has an atom. The fine law has missing mass because some completions occur on the broader scale.

**Tied least weights.** [Theorem 8.1](number-fields/prime-splitting/prime_splitting_transition/paper.pdf#page=8) treats $z\ge2$ letters with minimum probability $w$ in a fixed product alphabet. The independent prime trials may have coordinate errors $O(p^{-1/2})$. For *arbitrary* repetition requirements $m=m_r\ge1$, set $N=z^r$, $\alpha=w^r$, and solve

$$
N e^{-u}\sum_{j=0}^{m-1}\frac{u^j}{j!}=1,\qquad
h=1-\frac{m-1}{u}.
$$

The completion index $J$ has $h(\alpha J-u)$ converging to the standard Gumbel law. All letters of the last word have minimum weight with probability tending to one. The proof compares counts simultaneously by thinning a continuous-time Poisson process. The integrated rate error on the fluctuation scale is $O(r\sqrt{r\alpha})$, even for very large $m$. This covers conjugacy-class weights of groups with nontrivial center **if** the stated sampling law holds. The [finite checks](number-fields/prime-splitting/prime_splitting_transition/check_ties.py) test the thinning probabilities exactly and compare 60 numerical gamma tails. The field-height limit still comes first.

For [partial coverage](number-fields/prime-splitting/partial_prime_splitting_research/README.md) and [repeated subset coverage](number-fields/prime-splitting/prime_covering_transition/README.md), common observations contribute to many subsets at once. Independent word clocks alone cannot replace that dependence calculation. [Robust fingerprints](number-fields/prime-splitting/robust_prime_fingerprints/README.md) ask for pair separation under corruptions. For backward iteration, compare the [single tree](number-fields/prime-splitting/quadratic_preimage_trees/README.md) with the [growing conditioned forest](number-fields/prime-splitting/split-preimage-forests/README.md).

## Zeros and observations

The [integrated article](analytic/dirichlet-grh/README.md) and [subsection finder](analytic/dirichlet-grh/SUBSECTIONS.md) are the first stop for the Dirichlet GRH deductions. The following results use several inequivalent notions of observation.

| Topic | Comparison |
| --- | --- |
| [Euler agreement](analytic/euler-agreement/README.md) | Disagreement of full Euler polynomials for Dirichlet products has a spectrum of order type $\omega^n$. The Artin problem permits nonabelian representations and reports $\omega^{\lfloor3n/2\rfloor}$. Neither order type computes the number of queries for a fixed character group. |
| [Detection through primes and subfields](analytic/zeta-detection/README.md) | A local window, one filter at dyadic scales and one shrinking window per octave impose different precision requirements. Positive induction for alternating groups or projective linear groups instead optimizes the field degree and the multiplicity loss. |
| [Recovery](analytic/prime-recovery/README.md) | [Density-zero agreement](analytic/prime-recovery/magnitude_rigidity_2026-11-29/README.md) strengthens identification on a complete polynomial schedule. Keep the [sparse-sample argument](analytic/prime-recovery/dirichlet_magnitude_recovery/README.md) for its quantitative sampling model. Sparse dictionaries, unknown calibration and finite Euler omissions must be specified separately. |
| [Zero statistics](analytic/zeta-zero-statistics/README.md) | At the first differing prime $p$, [equivalence of Gaussian path laws](analytic/zeta-zero-statistics/dirichlet_prime_observation_threshold/README.md) through $\log p$ and [equality for integrated paths](analytic/zeta-zero-statistics/observation-horizon/README.md) under the same-parity conditions have compatible meanings. Equality is stronger, and integrating or changing the observation may discard information. These are probabilistic models built from zero data. |
| [Theta and inertia](analytic/theta-inertia/README.md) | The [second term](analytic/theta-inertia/hankel_threshold_second_term/README.md) sharpens the first negative degree by $m\log\log m/(8T)$ with remainder $O_\chi(m)$. The [inertia profile](analytic/theta-inertia/theta-inertia/README.md) still counts *all* negative directions. Matrix size and polynomial degree differ by one. |
| [Prime races](analytic/prime-races/README.md) | Kernel rigidity controls deviations near a record. The cusp and conductor laws identify features of a limiting profile. The completely split deficit uses group invariants and a different observable. |
| [Positive averages](analytic/prime-averages/README.md) | Balancing $d$ errors with at most $d+1$ common cutoffs requires removing central zeros. A covariance lower bound for shifted errors addresses variation across cutoffs. |
| [Prime products](analytic/prime-products/README.md) | Fixed-box quota approximations and the growing-box Gaussian cutoff have different uniformity requirements. The matrix-lift problem also imposes determinant and size conditions. |
| [Ramanujan bias](analytic/ramanujan-l-functions/README.md) | The signed prime-power sum feeds a gamma comparison and total positivity argument for real critical points. These statements use the modular discriminant weight. |

## Arithmetic of fields

- In [arithmetic equivalence](number-fields/arithmetic-equivalence/README.md), [sextic fields](number-fields/arithmetic-equivalence/sextic-prime-densities/README.md) give sharp densities $1/9$ for degree-one count disagreement and $1/8$ for full splitting disagreement. Forgetting cycle lengths can only decrease disagreement. For a *least* witness compare the [second moment](number-fields/arithmetic-equivalence/arithmetic_equivalence/README.md) and the [progression certificate](number-fields/arithmetic-equivalence/frobenius_prime_certificates/README.md), which uses twisted hypotheses.
- In [class numbers and Artin functions](number-fields/class-numbers/README.md), distinguish the finite enumeration of reduced forms from the analytic exclusion of larger discriminants. The CM class-number bounds require the specified zero-free region. They do not by themselves supply a twist-uniform prime certificate.
- In [quadratic forms](number-fields/quadratic-forms/README.md), distinct positive squares imply positive squares, so the distinctness requirement can only enlarge the exceptional set. The two prime-value classifications differ by a coprimality condition on the variable.
- For [primitive rotations](number-fields/primitive-roots/README.md), simultaneous generation in norm-one groups requires joint local tests. A one-cycle shuffle and a progression with common primitive difference impose different simultaneous conditions.

## Singular moduli

The [relative-degree guides](singular-moduli/sparse-relations/README.md) distinguish the rational orbit from an orbit over a coefficient field. The [11,841-order result](singular-moduli/sparse-relations/quartic-sparse-support-11841-orders/README.md) feeds the [53,862-order proof](singular-moduli/sparse-relations/quartic-sparse-support-53862-orders/README.md). The [completion through class number 100](singular-moduli/sparse-relations/quartic-five-terms-through-class-number-100/README.md) adds 4,681 orders, including a case requiring two reductions. These are dependent certificates. For class number six the [subfield census](singular-moduli/sparse-relations/sextic-coefficient-field-census/README.md) feeds the [arbitrary-field argument](singular-moduli/sparse-relations/sextic-sparse-support-arbitrary-fields/README.md). A conclusion at relative degree below six leaves the full rational degree-six problem open at six discriminants.

At [discriminant −87](singular-moduli/discriminant-87/README.md) normalize the support by translation as $0<a<b<c<d<e$ with initial exponent 0. A dependent support must meet **all** of these necessary conditions.

| Condition | Why it is needed |
| --- | --- |
| $e\ge321$, $d\ge129$, $e-a\ge161$ | [Full span](singular-moduli/discriminant-87/smd87-span-gap/README.md) and [two end gaps](singular-moduli/discriminant-87/smd87-two-sided-outliers/README.md). The upper-outlier width 128 subsumes 96. The stronger upper-cutoff right side is smaller by $57209+4503a+4500(b+c+d)$ at equal left side $1352e$. The span certificate is still needed. |
| $a>64$ or $e-b>64$ | [Two followed by four](singular-moduli/discriminant-87/smd87-pair-quartet/README.md). |
| $b>80$ or $e-c>80$ | [Two triples](singular-moduli/discriminant-87/smd87-two-triple/README.md). |
| $c>20$ or $e-d>20$ | [Four followed by two](singular-moduli/discriminant-87/smd87-quartet-pair/README.md). Reversing the order of the blocks changes the estimates. |
| Neither one class nor two balanced classes modulo 4 | [Fourth-power determinant](singular-moduli/discriminant-87/smd87-fourth-powers/README.md). It covers every nonzero fourth-power multiple. |
| No five progression slots of unit step modulo 504 | [All unit steps](singular-moduli/discriminant-87/smd87-three-primes/README.md) and the [wider pair census](singular-moduli/discriminant-87/smd87-progression/README.md) produce certificates for every distinct lift. The [finite-precision obstruction](singular-moduli/discriminant-87/smd87-three-prime-limit/README.md) explains why the remaining residue tests cannot settle everything. |

For the [other five exceptional orders](singular-moduli/sextic-gaps/README.md), the 4–2 split modulo three at −432 and −1323 differs from the 4–1–1 obstruction at −675. The [−339 and −348 paper](singular-moduli/sextic-gaps/smd339-348-six-power-certificates/README.md) certifies all nonzero powers divisible by 2 and 63 respectively. The [dyadic conductor range](singular-moduli/sparse-relations/dyadic-cm-exact-support-for-powers/README.md) permits a choice of two underlying fields and requires powers divisible by 91. The [factorial density](singular-moduli/sparse-relations/factorial-cut-density-and-fixed-cubics/README.md) concerns all nonzero powers. Its [deficit distribution](singular-moduli/sparse-relations/factorial-excess-and-support-deficit/README.md) quantifies how a weaker target can succeed more often.

## Points and undecidability

| Problem | How to choose the reduction |
| --- | --- |
| [Rational points](diophantine-geometry/rational-points/README.md) | Use the [all-subrings construction](diophantine-geometry/rational-points/rational_point_universality_2/README.md) for simultaneous preservation over subrings of the rationals. The [octic with two auxiliary fields](diophantine-geometry/rational-points/rational_point_universality/README.md) supplies a degree-one zero-cycle because $3-2=1$. This alone does not give a rational point. The [sparse circuit](diophantine-geometry/rational-points/sparse_rational_points/README.md) controls local equation size. |
| [Integral points](diophantine-geometry/integral-points/README.md) | A finite locus can have uncomputably large height or size. The [marked family](diophantine-geometry/integral-points/smooth_diophantine_undecidability/README.md) promises a point in every instance. The [counting construction](diophantine-geometry/integral-points/finite_integral_points_noncomputable/README.md) and the [infinitude test](diophantine-geometry/integral-points/integral-orbits/README.md) change the question. The single-fold representation premise matters for controlling fibers. |
| [Maps](diophantine-geometry/diophantine-maps/README.md) | Locating difficult inputs on squares and confining them to one ray give different promises about efficient inversion elsewhere. |
| [Nearly round spheres](diophantine-geometry/algebraic-spheres/README.md) | Octics improve the degree bound, but a supplied pole changes existence to a second-point problem. The [distance-spectrum construction](diophantine-geometry/algebraic-spheres/rational_isolation_research/README.md) gives an exact projected set. The complexity of its closure also uses a definability assumption. |
| [Rational subspaces](diophantine-geometry/rational-subspaces/README.md) | Extending a marked plane on a smooth cubic encodes a projective scheme. Existence of a rational line through a specified point of an affine graph is another problem, even on an abstract affine space. |

## Ranks and towers

Start with the [constituent classification](elliptic-ranks/README.md). In the simultaneous case the cubic factor is shared. Giving every curve an unrelated cubic changes the counting problem. The [rank-vector paper](elliptic-ranks/simultaneous_multiquadratic_ranks/README.md) uses this shared factor, while [twist densities](elliptic-ranks/twist-rank-densities/README.md) realize a law by varying a common twist. Arithmetic realization and finite Boolean algebra have separate hypotheses.

The [tower with maximal local composita](elliptic-ranks/universal_multiquadratic_tower/README.md) and the [tower with prescribed split primes](elliptic-ranks/universal_arithmetic_tower/README.md) both produce an eventual half-degree term. At a prime required to split completely the completion is the base field, so it cannot simultaneously contain the full local elementary abelian extension. The local specifications explain why both constructions matter.

For [random flags](rank-fluctuations/README.md), a one-level census controls marginal ranks. The functional law tracks dependence along the flag, and the independent cubic term changes the Gauss sum. Equality of all limiting moments still permits the two parity laws to give different point masses at zero.

For [graph towers](graph-towers/README.md), the general moment inequality $dt\le m$ comes from a determinant argument. Equality for even moments with $t\ge3$ further forces independent lines with root-of-unity structure under the stated characteristic bound. Arbitrary delay of a spanning-tree valuation and arbitrary periods of a sandpile rank correction are different conclusions.

## Divisors and patterns

In [divisor laws](divisor-laws/README.md), independent partitions give intersection dimension $\max(1-k(1-\log 2),0)$. At four partitions this vanishes, but dimension zero alone would not show that only two endpoints remain. The stronger endpoint result needs its separate proof. Two divisors sampled from one partition share their contraction factors. Their ratio law cannot be obtained by taking two independent partitions. The [marked joint limit](divisor-laws/marked_joint_pd_proof/README.md) adds residue information and a cancellation premise to the [consecutive-integer problem](divisor-laws/divisor_phase_transition/README.md).

In [prime patterns](prime-patterns/README.md), fixing the field and growing the cube dimension differs from fixing the dimension and growing the discriminant. For the [fifth-power exceptional list](prime-patterns/prime_power_cutoffs/README.md) distinguish an unconditional search up to a cutoff from a global assertion using Dirichlet GRH.

## Digits, periods and foundations

- In [digits of π](pi-digits/README.md), the longest shared arguments are the quantitative interpolation sections of the [digit changes](pi-digits/pi_digit_changes/README.md), [local blocks](pi-digits/pi_local_blocks/README.md) and [hierarchical digits](pi-digits/pi_hierarchical_digits/README.md) papers. Their outputs differ. One treats prediction errors and sums of shifts, one gives a finite local vocabulary bound and multiplier averages, and one controls scale-dependent binary block partitions. The affine-transform [edit bound](pi-digits/pi_robust_digits/README.md) permits growing heights. The [piecewise bound](pi-digits/pi_edit_distance/README.md) charges model changes. None proves normality of π.
- In [periods](periods/README.md), taking the field of fractions makes a reciprocal available but says nothing about membership in the original ring. The [reciprocal obstruction](periods/reciprocal-pi/README.md), [relative comparison](periods/relative-periods/README.md) and [CM gamma identities](periods/cm_gamma/README.md) require their own period assumptions.
- In [A198683](periods/a198683-schanuel/README.md), identical formal keys certify mergers at 12. The independent interval check separates all 2,926 classes there. At 13 compare the [value-only run](periods/a198683-schanuel/logs/direct_arb_n13_prec9000.txt) with the [log-modulus check](periods/a198683-schanuel/logs/uncond_n13_prec9000.txt). The second resolves the four wide representatives and the close pair. One symbolic class remains outside the separated set. The exact counts at 13 and 14 use the stated Schanuel hypothesis. At 15 a branch test depends on the half-open interval $(-2,2]$. Its heuristic probability cannot certify the outcome. The 18-copy run stopped during certification.
- For [RH in PRA and iPRA](riemann-hypothesis/README.md), separate the local analytic inequality, an effective rational search and the internal proof of termination. A sharper determinant loss does not bound every projection denominator. A working auxiliary Lean file or a numerical test of vertical truncation does not discharge the full chain of obligations.
