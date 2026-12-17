# Ramsey results by quantifier and hypothesis

[Ramsey theory](README.md) · [Library](../README.md)

## Arithmetic progressions

A graph fixed **before** thinning a set of integers gives a different problem from a graph selected **after** the sample is revealed. The [fixed versus adaptive comparison](arithmetic-ramsey/ramsey_quantifier_gap/paper.pdf) uses the stated quantitative Szemerédi input on the positive side. The [adaptive construction](arithmetic-ramsey/adaptive_arithmetic_ramsey/paper.pdf) improves the earlier obstruction by finding a triangle-free graph that hits all progressions on almost the entire sample. At $k=3$ its upper range is $N^{-1/3}$ up to logarithms. The [endpoint graph](arithmetic-ramsey/endpoint_ramsey_threshold/paper.pdf) uses only endpoints and forbids a prescribed clique. Its exponent $2/(2+s(k-2))$ gives $2/5$ at $k=s=3$. These thresholds need not coincide. The adaptive graph can use other pairs.

Use the [sparse density theorem](arithmetic-ramsey/sparse_szemeredi_research/main.pdf) for the number of progressions in every dense subset. For a finite palette start with [quasipolynomial bounds](arithmetic-ramsey/quasipolynomial_ramsey_bounds/quasipolynomial_ramsey_bounds.pdf). For monochromatic versus rainbow progressions see the [sparse canonical study](arithmetic-ramsey/sparse_canonical_ramsey/sparse_canonical_ramsey.pdf). Its gap for equal pairwise gcds is addressed below.

## Equal-GCD tuples

[Study 42](equal-gcd-ramsey/equal-gcd-sunflowers/paper.pdf) identifies the ordinary sunflower constant. The [canonical paper](equal-gcd-ramsey/canonical_gcd_ramsey_research/paper.pdf) adds one private coordinate per coloring and uses valuation layers for prime powers. Assuming the fixed-base sunflower estimate, its critical rate is $h_r(\alpha)$ when the number of unrestricted colorings divided by $\log N/\log\log N$ tends to $\alpha$. At a larger scale the word capacity governs saturation.

The joint transfer gives an additive $\log P$ term for further palettes of sizes below $r$ with product $P$ and $\log P=o(\log N)$. The proof must pay for distinguishing repeated underlying sets. A fresh prime on every entry costs only $o(\log N)$ in log size, even after all copies. The same proof uses irreducibles for monic polynomials. The [finite bound](equal-gcd-ramsey/canonical_gcd_ramsey_research/paper.tex) also optimizes the deletion argument over a fixed sample size. The [finite-ring density gap](progression-free-polynomials/finite-ring-density-gap/density_gap.pdf) concerns nonunit geometric ratios, so its ring assumptions and notion of density differ.

## Euclidean configurations

The following comparisons use the tensor criterion where stated in the manuscripts. The input remains an assumption of this review.

| Problem | Which claim survives the comparison? |
| --- | --- |
| [Algebraic anchors](euclidean/ramsey-anchors/anchored_spherical_ramsey/paper.pdf) | Three arbitrary added points are safe for the spherical result under its hypotheses. The [five-anchor theorem](euclidean/ramsey-anchors/ramsey_five_anchor_rigidity/paper.pdf) addresses the internal cross-ratios of further points. [Quadratic charts](euclidean/ramsey-anchors/ramsey-circle/ramsey-circle.pdf) show why arbitrary circle samples need not obey a fixed covering bound. [Elliptic loci](euclidean/ramsey-anchors/elliptic-ramsey/elliptic/elliptic_ramsey.pdf) describe moduli of labeled configurations. |
| [Fixed metric or variable metric](euclidean/ramsey-metrics/ramsey_metric_universality/paper.pdf) | The general spectrahedral result extends polyhedral universality. The [one-parameter proof](euclidean/ramsey-metrics/ramsey_spectrahedral/paper.pdf), [rank-preserving frame proof](euclidean/ramsey-metrics/ramsey_spectrahedral_universality/paper.pdf) and [explicit rational construction](euclidean/ramsey-metrics/spectrahedral_ramsey_universality/paper.pdf) give different controls on coordinates, rank and size. The closed cone includes semidefinite boundary points. Actual metrics are in the relative interior after reduction to the supporting face. |
| [Independent rotations](euclidean/ramsey-orbits/independent_rotation_ramsey_2026-12-02/paper.pdf) | For two phases every sample through 18 points works. At 19 use [lack of central symmetry](euclidean/ramsey-orbits/ramsey_orbit_exact_2026-12-02/paper.pdf), the full criterion. At 20 none work. The [interpolation test](euclidean/ramsey-orbits/independent_phase_ramsey_exact_threshold/paper.pdf) supplies an independent two-variable obstruction. The [sharp higher-dimensional theorem](euclidean/ramsey-orbits/independent_rotation_ramsey_sharp_thresholds/paper.pdf) also treats three and more phases. [One-phase frequencies](euclidean/ramsey-orbits/ramsey_frequency_threshold/ramsey_frequency_threshold.pdf) have algebraic dependencies, so that threshold uses a different sumset. |
| [Jets](euclidean/ramsey-recognition/ramsey_jet_hierarchy/paper.pdf) | No dimension-independent order suffices. A [dimension-dependent finite order](euclidean/ramsey-recognition/ramsey_uniform_jet_bound/paper.pdf) for transcendence degree at most one is consistent with this. [Recognition from names](euclidean/ramsey-recognition/ramsey_recognition_research/paper.pdf) needs to detect exact relations from approximations. An order bound alone cannot decide equality from finite precision. |
| [Generic parameter counts](euclidean/ramsey-thresholds/multiparameter_euclidean_ramsey/paper.pdf) | Use the [unbounded-dimension extension](euclidean/ramsey-thresholds/ramsey_phase_extension/paper.pdf) only in its stated corank range. The [Helly number](euclidean/ramsey-thresholds/ramsey_helly_research/paper.pdf) concerns all configurations and small witnesses of failure. The [finite core](euclidean/ramsey-anchors/ramsey_finite_core/paper.pdf) instead controls a set whose every finite subset is Ramsey. |

## Fractal distances

The [fractal paper](euclidean/fractal-ramsey/fractal_euclidean_ramsey/fractal_euclidean_ramsey.pdf) selects a vertex color by countable stability of Hausdorff dimension before taking almost every projection. The Falconer input gives a positive-measure distance set. Restriction to a finite grid then permits arbitrary distance colorings. Each distance may come from a different pair.

For every sufficiently small scale there are many translations. An anchor chosen before the scale works for a set of scales of density one at zero. Requiring it to work for every small scale would force an interval, which does not follow from positive measure. A null distance set below the dimension threshold obstructs the measure conclusion alone.

## Graph thresholds and multiplicities

[Mixed cliques](graph-ramsey/mixed_ramsey_research/paper.pdf) supply a sharp asymptotic in their triangle regime. The [flag transfer](graph-ramsey/flag_ramsey_transfer/paper.pdf) accommodates additional forbidden larger cliques with a logarithmic loss. The [link profiles](graph-ramsey/ramsey_link_profiles/paper.pdf) concern growing local structure in the host. None of these order estimates counts the fraction of monochromatic copies in the large-host limit.

For multiplicities, the [symmetric construction](ramsey-multiplicity/sidorenko-exponent/multiplicity.pdf) controls additional edge-colored patterns and the [unequal-palette construction](ramsey-multiplicity/ramsey-multiplicity/paper.pdf) prescribes different color proportions. Equal leading exponents do not imply either secondary guarantee. The [expander construction](ramsey-multiplicity/sidorenko_expander_amplification/paper.pdf) amplifies a specified Sidorenko deficit. The [force study](ramsey-multiplicity/triforce_ramsey_research/paper.pdf) instead constrains the subpolynomial correction after the leading exponent is fixed.

The detailed proofs added here concern palette transfer, supersaturation, common scales and the order of the fractal quantifiers. The guide compares the remaining statements and restrictions without independently verifying each external theorem or finite-field certificate.

## When the lengths themselves are surreal

[Fix the dimension and allow several scales](../surreal-numbers/distance-geometry/ramsey-scales/README.md) to get an exact multicoloring recursion. Its one-vertex argument covers triangles in dimension at least three. [Fix the triangle and allow dimension to grow](../surreal-numbers/distance-geometry/ramsey-triangles/README.md) to get the circumradius criterion, which allows infinitesimal sides. A right triangle with an infinitesimal leg passes it. For arithmetic progressions under translations alone, the [monomial patterns paper](../surreal-numbers/omnific-integers/monomial-patterns/README.md) distinguishes a fixed finite palette from quantification over every set-sized palette.
