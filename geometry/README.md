# Geometry and topology

[Library](../README.md) · [Source dates](../REGISTRY.md) · [Results and proof checks](REVIEW.md)

Choose the geometric constraint or invariant, from volume, rigid motion and X-rays to algebraic cycles, convex stability, torus isoperimetry and the dimensions of projections.

**84 reading directories** · [Minimum-volume enclosing tetrahedra](tetrahedra/README.md) · [Shortest paths and rigid motion](convex-bodies/README.md) · [Convex duality, entropy and Minkowski stability](convex-duality/README.md) · [Ellipsoid enclosure of curves and surfaces](ellipsoid-enclosure/README.md) · [Isoperimetric phase transitions on the cubic torus](torus-isoperimetry/README.md) · [Chow groups and abelian varieties over finite fields](algebraic-cycles/README.md) · [Dissections and color patterns](discrete-geometry/README.md) · [X-ray tomography of knots and links](tomography/README.md) · [Maps, paths and planar dust](maps-and-paths/README.md) · [Projection dimensions of self-similar measures](fractal-projections/README.md) · [Ehrhart numerators and fractional matchings](lattice-polytopes/README.md) · [Integral Gram determinant minima](gram-extrema/README.md)

## Convex geometry and motion

### [Minimum-volume enclosing tetrahedra](tetrahedra/README.md) (60)

The [overview paper](tetrahedra/tetrahedra-overview.pdf) ([TeX](tetrahedra/tetrahedra-overview.tex)) traces the cube conjecture from the factor 9 down to 5.2427183917… in the unrestricted case. Follow the separate arguments for sharp projection bounds, centrally symmetric bodies, contact inequalities, reflected tetrahedra and four common sections. The [Lean 4 project](tetrahedra/Lean/README.md) proves the analytic bound 1350/229 and the exact cube minimum. Its [proof guide](tetrahedra/Lean/GAP-STARS.md) explains the contact argument.

For enclosing 4-simplices, [T59–T60](tetrahedra/enclosing_simplices_R4/README.md) gives the exact cube ratio 32/3, a general upper bound of 256000000/8135759 and a bound of 6400/247 under central symmetry. [Pages 23–24](tetrahedra/tetrahedra-overview.pdf#page=23) explain the section method and the exact prism and cone formulas in every dimension d ≥ 2. The [Lean guide](tetrahedra/Lean/README.md) lists the formal results and their hypotheses.

For enclosing 5-simplices, [T61](tetrahedra/enclosing_simplices_R5/README.md) uses six common sections and an inscribed reflection to bound the volume ratio by **78125/313**. [Page 25](tetrahedra/tetrahedra-overview.pdf#page=25) explains how the twenty triple directions work with and without central symmetry.

### [Shortest paths and rigid motion](convex-bodies/README.md) (2)

Both constructions use smooth convex surfaces close to spheres. One asks whether a shortest path can be computed. The other asks whether fitting orientations can be joined by continuous motion.

### [Convex duality, entropy and Minkowski stability](convex-duality/README.md) (2)

The Mahler paper relates volume products of convex bodies to the entropy and covariance of dual log-concave densities. The Minkowski paper asks how a change in surface area measures affects the corresponding cone-volume measures.

### [Ellipsoid enclosure of curves and surfaces](ellipsoid-enclosure/README.md) (3)

How quickly may the semiaxes of an ellipsoid decay if it must contain a rigid copy of every curve of unit length? The answer for curves contrasts with a flat square in Hilbert space meeting each translated Hilbert–Schmidt ellipsoid in zero area.

### [Isoperimetric phase transitions on the cubic torus](torus-isoperimetry/README.md) (2)

Droplets, tubes and slabs compete to minimize perimeter at fixed volume on a flat cubic torus. Assuming the cited classification, these papers determine how nesting constraints and weak Coulomb repulsion change the transitions between shapes.


## Incidence, maps and invariants

### [Chow groups and abelian varieties over finite fields](algebraic-cycles/README.md) (2)

These papers relate algebraic cycles over finite fields to the action of Frobenius. One computes ranks of Chow groups under a Tate hypothesis, while the other asks which classes generate the Chow rings of every power of an abelian variety.

### [Dissections and color patterns](discrete-geometry/README.md) (3)

Choose the rectangle problem to count subdivisions up to symmetry. Choose the bullseye problem to ask which colored point configurations can be realized by translation.

### [X-ray tomography of knots and links](tomography/README.md) (2)

Study the ambiguity of X-ray measurements of wires and knots. For recognition from a knot diagram, see the separate unknot recognition collection.

### [Maps, paths and planar dust](maps-and-paths/README.md) (4)

Start with the globe for almost-everywhere metric preservation or the bowl for steepest descent. The dust studies distinguish the length of a path from the amount it must turn.

### [Projection dimensions of self-similar measures](fractal-projections/README.md) (1)

As the direction of projection varies, how many Hausdorff dimensions can the projected measure have? Under the one-dimensional entropy-rate premise, scalar self-similar measures have at most countably many projection dimensions, even with exact overlaps.


## Lattices and integral geometry

### [Ehrhart numerators and fractional matchings](lattice-polytopes/README.md) (1)

Lattice-point counts of dilated polytopes connect to fractional perfect matchings in graphs. The face of coordinate sum two determines which coordinate subsets contribute.

### [Integral Gram determinant minima](gram-extrema/README.md) (2)

For a rank-two integer matrix, fixing the number of zero two-column minors constrains its possible Gram determinant. Dividing by the squared gcd of all minors removes a lattice scaling factor.

## Related topics

[Algebraic anchors and Ramsey sets on spheres](../ramsey-theory/euclidean/ramsey-anchors/README.md) · [Metric cones and semidefinite constraints in Ramsey theory](../ramsey-theory/euclidean/ramsey-metrics/README.md) · [Regularity of optimal transport](../analysis/optimal-transport/README.md) · [Integer, convex and semidefinite optimization](../complexity-theory/games-and-optimization/optimization/README.md) · [Rational and integral periodic orbits](../analysis/rational-dynamics/README.md) · [Unknot recognition](../unknot-recognition/README.md)

## Related papers in complexity theory

- [Recognizing generic global rigidity](../complexity-theory/matrices/graph-matrices/deterministic_global_rigidity/deterministic_global_rigidity.pdf) · [Graph structure and matrix algorithms](../complexity-theory/matrices/graph-matrices/README.md)
- [Integral Gram factors with prescribed codimension](../complexity-theory/algebra-and-transforms/computational-number-theory/integral-gram-factors/gram_factorization.pdf) · [Computational number theory and lattice algorithms](../complexity-theory/algebra-and-transforms/computational-number-theory/README.md)
