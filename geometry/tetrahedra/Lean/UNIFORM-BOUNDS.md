# Explicit bounds for enclosing simplices

[Project guide](README.md) · [Proof modules](EnclosingTetrahedron/README.md) · [Assumption audit](EnclosingTetrahedron/Audit.lean)

The question is how much volume one must pay to enclose a convex body $K$ in a simplex. Write $\rho(K)$ for the least enclosing simplex volume divided by the body's volume. The formal definition is [Simplex.ratio](EnclosingTetrahedron/SimplexRatios.lean). Its numerator is a determinant infimum, which [Simplex.minimum_eq_hull_inf](EnclosingTetrahedron/SimplexHull.lean) identifies with the infimum over genuine simplex hulls.

The new declarations are in `EnclosingTetrahedron.Uniform`. To see the exact hypotheses, import `EnclosingTetrahedron` and use `#check` on the qualified names below.

## What is proved

For $d\ge 3$ set

$$
F_d=(d-1)!,\qquad B_d=(d-1)\left(\frac{d-2}{2}\right)^{d-1},\qquad
R_d=\frac{d^{d-1}}{\max(F_d,B_d)^{1/d}}.
$$

| Lean result | Scope |
| --- | --- |
| [beats_classical](EnclosingTetrahedron/UniformSupport.lean), [shared_wins](EnclosingTetrahedron/UniformComparison.lean) | $R_d<d^{d-1}$ for every $d\ge3$, and $B_d>F_d$ for $d\ge6$. These compare explicit constants. |
| [Frame.witnesses](EnclosingTetrahedron/UniformFinite.lean) | Every optimal frame of every compact convex body with interior contains a finite configuration with edge cost at least $d\max(F_d,B_d)^{1/d}$. |
| [ratio_of_finite](EnclosingTetrahedron/UniformFinite.lean) | The general conclusion $\rho(K)\le R_d$ follows **assuming** the finite hull inequality below. Proving that inequality remains open in this development. |
| [parallelotope](EnclosingTetrahedron/UniformComparison.lean) | Every nonsingular affine image of a cube satisfies the bound without the hull hypothesis. |
| [four, lift_bound, five_prism_cone](EnclosingTetrahedron/UniformProducts.lean) | The bound holds unconditionally for all four-dimensional bodies, and for prisms and pyramids over them. Each further lift only needs the classical estimate on its base. |
| [large_determinant](EnclosingTetrahedron/UniformMoments.lean), [width_enclosure](EnclosingTetrahedron/UniformPolar.lean) | A probability law supported on compactly many width directions gives an enclosure estimate in terms of its second moment. |
| [general_polar_bound, symmetric_polar_bound](EnclosingTetrahedron/UniformPolar.lean) | The large-dimension estimate follows with the geometric assumptions listed below. |

## Why a finite set suffices for the edge proof

[UniformFrame](EnclosingTetrahedron/UniformFrame.lean) maximizes the determinant over a compact set of affine maps into the coordinate simplex. In the resulting coordinates every point has $d+1$ nonnegative entries summing to $d$. Deleting coordinate zero gives a chart in $\mathbb R^d$. Write $H$ for $d!$ times the volume of the chart image. The enclosing ratio is at most $d^d/H$.

[UniformContact](EnclosingTetrahedron/UniformContact.lean) proves that the point with one zero and all other entries one belongs to the body for every choice of the zero. These are the facet centroids. Strict separation at a missing centroid gives a functional nonpositive throughout the body and positive at the centroid. Perturbing the diagonal entries of the remaining coordinates in that direction preserves feasibility for small positive parameters. The derivative of the determinant would be positive, contradicting optimality.

[UniformSupport](EnclosingTetrahedron/UniformSupport.lean) chooses points $q_i$ maximizing the product of the directed gaps $G_{ij}=(q_j)_j-(q_i)_j$ for $i\ne j$. A small interior neighborhood supplies a strictly feasible tuple. Differentiating the product along segments in the body gives supporting inequalities. Optimality bounds the tangent determinant, and [UniformDeterminants](EnclosingTetrahedron/UniformDeterminants.lean) turns this into $\sum_{i\ne j}\log G_{ij}\ge 0$. The Lean argument uses row expansion, permutation averaging and a determinant sign proof by continuous interpolation. It avoids enumerating trees.

[UniformAllocations](EnclosingTetrahedron/UniformAllocations.lean) groups edges in two ways. A triangle followed by stars gives $F_d$. Sharing each internal edge equally between its endpoints gives $B_d$. The same gap tuple supports both estimates. The proof of `edge_lower` allows any symmetric table of upper supporting levels.

Choose $r_{ij}$ maximizing $L_{ij}(x)=G_{ij}x_i+G_{ji}x_j$ in the body. Include the centroids, $q_i$ and $r_{ij}$ in a list $S$ of at most $(d+1)(d+3)$ points. Set

$$
C=\frac12\sum_i\sum_{j\ne i}\big(L_{ij}(r_{ij})-L_{ij}(q_0)\big),\qquad
V=d!\,\operatorname{vol}_d\big(\operatorname{chart}(\operatorname{conv} S)\big).
$$

The half compensates for counting both orientations. The reference point $q_0$ can be changed to any point with coordinate sum $d$, by `cost_constant`. Lean proves $d\max(F_d,B_d)^{1/d}\le C$ and $V\le H$. **The missing step is $C\le V$.** In `ratio_of_finite` it suffices to prove this for `Admissible q r`. Its tests require only nonnegative normalized points, positive off-diagonal gaps, and maximality of each chosen level on the finite list. No global optimality of a frame is part of that hypothesis.

An alternative entry point is [ratio_bound](EnclosingTetrahedron/UniformFrame.lean), which instead takes `EdgeComparison` on normalized bodies. The paper route uses mixed-volume monotonicity and a facet coefficient calculation. The existing [four-dimensional polynomial](EnclosingTetrahedron/ParallelVolume.lean) is dimension-specific.

## The independent estimate from widths

A vector $y$ belongs to $Y$ when $\langle y,x-z\rangle\le1$ for all $x,z\in K$. Thus $Y$ is the polar of $D=K-K$. For any probability law on a compact subset of $Y$ with integrable coordinate products put $\Sigma=\mathbb E[yy^\top]$. Integrating the squared determinant a row at a time shows that some matrix of directions satisfies $|\det M|^2\ge d!\det\Sigma$. Translating the coordinate minima of $MK$ to zero places the image in the unit cube and hence in the coordinate simplex of intercept $d$. Lean obtains

$$
m_d(K)\,d!\sqrt{d!\det\Sigma}\le d^d.
$$

The uniform-law specialization `polar_enclosure` proves compactness of $Y$ and constructs the probability measure from positive real volume. The definition of $\kappa_d$ uses the Euclidean sum of squares, independently of the ambient function space norm.

With $b=\binom{2d}{d}$ the conclusion of `polar_bound` is

$$
\rho(K)\le
\frac{d^d\,B\,b\,\sqrt{(d+2)^d}}{2^d\,d!\sqrt{d!}\,\kappa_d}.
$$

The following inequalities are arguments to the theorem. They remain to be proved in Lean for general bodies.

1. Rogers–Shephard gives $|D|\le B|K|$ for $B=b$. For origin-symmetric bodies Lean proves $|D|=2^d|K|$ and uses $B=2^d$.
2. `PolarProduct` is the Kuperberg bound $b|D||Y|\ge 2^d\kappa_d^2$.
3. `BallMoment` is $|Y|\le\kappa_d\sqrt{(d+2)^d}\sqrt{\det\Sigma}$ for the uniform law on $Y$. The paper uses a linear change of coordinates and comparison with a Euclidean ball.

The Stirling asymptotic is outside these results. The [audit](EnclosingTetrahedron/Audit.lean) checks for hidden axioms. It leaves the explicit hypotheses of conditional statements intact.

## Recheck

From this directory run

```sh
lake build EnclosingTetrahedron.Audit
```

For a smaller build use `lake build EnclosingTetrahedron.UniformFinite EnclosingTetrahedron.UniformPolar EnclosingTetrahedron.UniformProducts`.
