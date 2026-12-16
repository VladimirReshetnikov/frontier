# Results and proof checks beyond tetrahedra

[Geometry](README.md) · [Tetrahedra survey](tetrahedra/tetrahedra-overview.pdf) · [Library](../README.md)

## Enclosing maps and surfaces

The [harmonic ellipsoid](ellipsoid-enclosure/harmonic-ellipsoid/harmonic_ellipsoid.pdf) is universal up to rigid motion for rectifiable curves. Its inverse-linear axes are square summable. The [flat square](ellipsoid-enclosure/flat-square-escape/flat_square.pdf) has the Euclidean first fundamental form but meets each translated Hilbert–Schmidt ellipsoid in a null set. The domain dimension changes the conclusion. The latter paper also gives a finite-dimensional Lipschitz estimate not supplied by a regularity criterion alone.

In dimension $2m$ the [modulus paper](ellipsoid-enclosure/enclosure-modulus/papers/sharp_modulus.pdf) measures the variation of the $m$th derivative. The [endpoint proof](ellipsoid-enclosure/enclosure-modulus/papers/modulus_endpoint.pdf) ([source](ellipsoid-enclosure/enclosure-modulus/papers/modulus_endpoint.tex)) removes the strict doubling restriction. The shell allocation in a block ending at $B=2^{q+1}$ carries a factor $2^{-q}$ times the squared modulus at the *end* of the block. This makes the low-frequency sum converge even with doubling constant two. For an arbitrary rate, splitting each segment into equal pieces forces the effective dyadic bound $\inf_{l\ge0}2^l\omega(2^{-j-l})$. If that vanishes identically the top derivative is constant. A raw modulus integral alone could miss this constraint.

## Images, lengths and motion

| What is observable? | Result and boundary |
| --- | --- |
| Parallel beams | [Prescribed X-rays](tomography/Prescribed_Xray_Directions/Prescribed_Xray_Directions.pdf) assigns a partition of a finite link catalog to each direction. All unlisted views separate the objects. Its independent knot switches also realize every subset sum using a connected sum diagram and dispensable curls. |
| First contact from outside | [Indistinguishable wires](tomography/indistinguishable_wires/indistinguishable_wires.pdf) uses shielding at a fixed positive wire diameter and preserves the multiset of metal intervals on prescribed beams. Equality of line integrals alone would not supply this. |
| Distance on a convex surface | [Computable globe](convex-bodies/computable_globe/computable_globe.pdf) separates knowing the distance from computing a minimizing path. [Rigid placement](convex-bodies/motionless_fit/motionless_fit.pdf) separates a large measure of feasible orientations from continuity of motion. |
| Smooth gradients and metric maps | The [bowl](maps-and-paths/circular_bowl/circular_bowl.pdf) controls individual steepest-descent trajectories. [Flattening](maps-and-paths/globe_flattening/globe_flattening.pdf) makes an almost-everywhere metric assertion, which alone gives no global preservation of rectifiable lengths. |
| Avoidance of planar dust | [Infinite steering](maps-and-paths/infinite_steering_dust/infinite_steering_dust.pdf) allows nearly optimal length but forces infinite turning at a distinguished point. [Infinite length](maps-and-paths/planar_dust/planar_dust.pdf) concerns paths between distinct exterior points of a different set. Neither supplies the other construction. |

## Algebraic and variational comparisons

- **Gram determinants.** The [parity and rigidity paper](gram-extrema/integral_gram_phases/paper.pdf) gives a finite bound with $t=\binom n2-z$ nonzero minors. Its two lower branches become $1/2-c$ and $1-4c$ after normalization at $z/n^2\to c$. They meet at $c=1/6$. The explicit extremizers cover $5/36\le c<1/2$. The [finite-support reduction](gram-extrema/gram-limits/paper.pdf) treats all interior densities and bounds algebraic degree, with no replacement for the finite equality or stability arguments.
- **Cycles.** [Finite-field Chow classes](algebraic-cycles/abelian_type_chow_finite_fields/paper.pdf) and [generation from primitive relations](algebraic-cycles/chow-generation/arithmetic/chow_generation.pdf) use the stated Tate and Chow identifications. The semigroup bound addresses generation after that identification. The hard external arithmetic premise is separate.
- **Convex duality.** [Inverse stability](convex-duality/convex-inverse-stability/convexity/convex_inverse_stability.pdf) depends on the even logarithmic Brunn–Minkowski input. [Entropy and duality](convex-duality/mahler_entropy_duality/mahler_entropy_duality.pdf) use the stated Mahler and slicing inputs. Equality classifications must be checked against the normalization of volume and the symmetry assumptions.
- **Cubic torus.** [Nesting](torus-isoperimetry/torus_nesting_research/torus_nesting.pdf) constrains a family across a transition. [Weak repulsion](torus-isoperimetry/weak_repulsion_torus_2026-11-30/weak_repulsion_torus.pdf) perturbs a single-region objective. Both assume the cited classification. Uniformity on compact volume intervals cannot be extended to a transition without the separate comparison there.
- **Projection dimensions.** The [self-similar measure result](fractal-projections/projection_dimension_research/projection_spectrum.pdf) takes the entropy-rate dimension formula as a premise. The restriction to scalar homotheties matters when using signed scales.

## Discrete geometry

[Rectangle dissections](discrete-geometry/oeis_a049021_paper_and_code/paper.pdf) quotient finite combinatorial types by symmetries. [Universal square packings](discrete-geometry/universal-square-packings/universal_square_packings.pdf) instead fix the countable inventory and vary the topology of the uncovered null set. [Radial colorings](discrete-geometry/universal_bullseye/universal_bullseye.pdf) concern countable patterns, with no measurability requirement inferred from their existence. [Fractional matchings](lattice-polytopes/fractional_matchings/fractional_matchings.pdf) encode the sum-two face of a lattice polytope via a normalized all-ones vector. Face membership is the relevant feasibility condition.

The detailed derivations here concern the modulus endpoint, the crossing construction and the Gram phase comparison. Other entries identify which paper and hypotheses apply. They do not reproduce every proof or external classification.
