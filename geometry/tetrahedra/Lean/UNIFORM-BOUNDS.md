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

The main result is [Uniform.supremum_bound](EnclosingTetrahedron/UniformHull.lean). For the supremum $v_d$ of $\rho(K)$ over all compact convex bodies with nonempty interior, it proves

$$
v_d\le R_d<d^{d-1}.
$$

The intermediate constant is uniform over all bodies, so the strict improvement survives taking the supremum. No symmetry, regularity of the boundary or numerical certificate is required.

| Lean result | Scope |
| --- | --- |
| [beats_classical](EnclosingTetrahedron/UniformSupport.lean), [shared_wins](EnclosingTetrahedron/UniformComparison.lean) | $R_d<d^{d-1}$ for every $d\ge3$, and $B_d>F_d$ for $d\ge6$. These compare explicit constants. |
| [Frame.witnesses](EnclosingTetrahedron/UniformFinite.lean) | Every optimal frame of every compact convex body with interior contains a finite configuration with edge cost at least $d\max(F_d,B_d)^{1/d}$. |
| [finite_hull](EnclosingTetrahedron/UniformHull.lean) | The edge cost is at most the normalized volume of the finite hull. |
| [unrestricted, enclosing_simplex](EnclosingTetrahedron/UniformHull.lean) | Every compact convex body with nonempty interior in dimension $d\ge3$ has a minimizing simplex with $\rho(K)\le R_d<d^{d-1}$. |
| [parallelotope](EnclosingTetrahedron/UniformComparison.lean) | An independent proof for every nonsingular affine image of a cube, using the exact cube ratio. |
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

The half compensates for counting both orientations. The reference point $q_0$ can be changed to any point with coordinate sum $d$, by `cost_constant`. Lean proves

$$
d\max(F_d,B_d)^{1/d}\ \le\ C\ \le\ V\ \le\ H.
$$

The middle inequality is [finite_hull](EnclosingTetrahedron/UniformHull.lean). It works for any `Admissible q r` in positive dimension. The proof below uses disjoint simplices inside the finite hull. It requires neither mixed volumes nor a generic-position hypothesis.

## Proof of the finite hull inequality

Write $z_i(x)=x_i-1$. In these shifted coordinates, $\sum_i z_i=-1$ and the centroids are $-e_i$. All volumes below include the factor $d!$. Fix a finite set $S$ in a compact convex body $K$ containing all the centroids. For the moment suppose each coordinate has a unique maximizer $p_i$ on $S$. This auxiliary assumption is removed at the end. The test points $q_i,r_{ij}$ belong to $S$.

### Which simplices to use

Start with the centroid simplex of volume one. For each $i$, replace its vertex $-e_i$ by $z(p_i)$. This contributes $z_i(p_i)$ when positive. Throughout, a nonpositive contribution can be discarded when proving a lower bound.

For each $i<j$, project onto coordinates $i,j$ and follow the upper boundary from $p_i$ to $p_j$. Split it at a maximizer $y$ of $L_{ij}$ on $S$. Take an exposed segment from $a$ to $b$ along this chain, so $a_i>b_i$ and $a_j<b_j$. Replace vertices $-e_i,-e_j$ by $z(a),z(b)$. The absolute determinant and hence the normalized volume of this simplex is

$$
|[a,b]_{ij}|,\qquad
[a,b]_{ij}=z_i(a)z_j(b)-z_j(a)z_i(b).
$$

[HullPacking](EnclosingTetrahedron/HullPacking.lean) uses the rank-two identity $\det(I-AB)=\det(I-BA)$ to cover every pair, including pairs involving the coordinate omitted by the chart.

The normal of the projected segment is $(b_j-a_j,a_i-b_i)$. Its value at $z(x)$ is

$$
[x,b]_{ij}-[x,a]_{ij}\le [a,b]_{ij}\qquad(x\in S).
$$

Lean constructs the chain recursively. If a chord is not exposed, split it at a point maximizing its outward normal. The supporting inequalities at the two endpoints force the new point's abscissa to lie strictly between theirs. This decreases the number of intervening points on each recursive call. Equal projected endpoints need no segment.

### Why the interiors do not overlap

[HullZones](EnclosingTetrahedron/HullZones.lean) gives a way to recover the index set of a positive piece from an interior point $x$. Consider the least $t\ge0$ for which

$$
z_k(x)\le t\,z_k(v)\quad\text{for all }k,\qquad v\in\operatorname{conv} S.
$$

For the two-vertex replacement, let $\lambda,\mu$ be the barycentric weights of $a,b$. Taking $t=\lambda+\mu$ and $v=(\lambda a+\mu b)/t$ gives equality in $i,j$ and strict inequalities elsewhere, since the other vertex weights are positive. Applying the exposing normal to any competing representation shows that its scale is at least $t$, because $[a,b]_{ij}>0$. At scale $t$ both coordinates must be tight in every representation. Consequently two different pairs cannot claim the same point. The single-vertex case has exactly one forced coordinate. The original centroid simplex admits scale zero.

For a fixed pair the number $z_i(x)/t$ is strictly between $z_i(b)$ and $z_i(a)$. The open intervals for successive chords are disjoint. These arguments only need the finitely many support inequalities bundled in `Upper`. The formal volume argument uses compact subsets approaching the simplex interiors, so sharing a boundary is harmless.

### Why the volumes pay the entire cost

Test the first part of the chain against $q_i$ and the second against $q_j$. The differences of determinants telescope, giving a contribution at least

$$
[q_i,y]_{ij}-[q_i,p_i]_{ij}
+[q_j,p_j]_{ij}-[q_j,y]_{ij}.
$$

The terms involving $y$ equal $L_{ij}(y)-G_{ij}-G_{ji}$. Maximality lets us replace $L_{ij}(y)$ by $L_{ij}(r_{ij})$ for a lower bound. For each fixed $i$ the endpoint terms are controlled by the identity

$$
\sum_j[q_i,p_i]_{ij}=z_i(p_i)-z_i(q_i),
$$

which follows from the coordinate sum $-1$. Thus the $p_i$ terms cancel the one-vertex contributions. Finally $1+\sum_i z_i(q_i)=\sum_i(q_i)_i-d$, the common row sum of the gaps. This converts the sum of the remaining terms into exactly $C$. [HullAccounting](EnclosingTetrahedron/HullAccounting.lean) proves these identities and adds all the disjoint pieces.

### Removing ties

Choose any maximizing $p_i$ for each coordinate. Let $o$ be the mean of all the centroids and $f_i$ the mean of the centroids other than $-e_i$ in shifted coordinates. For $0<\varepsilon<1$ replace every test point $x$ by $(1-\varepsilon)x+\varepsilon o$ and add the points $(1-\varepsilon)p_i+\varepsilon f_i$. All these points belong to the original convex hull when it contains the centroids. The new $i$th peak is unique because $z_i(f_i)=0$ while $z_i(o)$ and all $z_i(f_j)$ for $j\ne i$ are negative.

The moved $r_{ij}$ need only be test points with symmetric supporting levels. They may cease to maximize on the enlarged list, which is why the chain proof chooses its own $y$. Both the gaps and the tested coordinate differences scale by $1-\varepsilon$. Therefore the cost becomes $(1-\varepsilon)^2 C$. Letting $\varepsilon$ decrease to zero in the fixed original hull proves $C\le V$. See [Hull.comparison and finite_hull](EnclosingTetrahedron/UniformHull.lean).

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

For a smaller build use `lake build EnclosingTetrahedron.UniformHull EnclosingTetrahedron.UniformPolar EnclosingTetrahedron.UniformProducts`.
