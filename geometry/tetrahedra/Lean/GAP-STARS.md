# How two sets of contacts give an enclosure factor below six

[Lean project](README.md) · [Module guide](EnclosingTetrahedron/README.md) · [Final theorem](EnclosingTetrahedron/Six.lean) · [Tetrahedra survey](../tetrahedra-overview.pdf)

Let $K$ be a compact convex body with interior in three-dimensional Euclidean space. Write $m(K)$ for the minimum volume of a tetrahedron containing it. The theorem `enclosing_tetrahedron_bound_joint_stars` gives

$$
m(K)\le \frac{1350}{229}|K| \qquad (1350/229 \simeq 5.89520).
$$

The useful freedom is **which four points of the body to measure**. Opposite supports give an exact row sum, but one gap can be too large for a useful determinant bound. A second set of points, chosen by maximizing the product of all twelve gaps, sacrifices that exact sum but controls the four column maxima together. A large gap uses part of a shared allowance, reducing what remains for the other columns. Both sets can be used with the same four tilted tetrahedra.

The argument starts from the minimum frame of [T09](../tetrahedral_star_contacts/star_contacts.tex), uses the joint optimization of [T37](../tetrahedral_gap_products/tetrahedral_gap_products.tex) and takes the reversed support coordinates used in [T55](../tetrahedral_four_sections_2026-12-15/tetrahedral_four_sections.tex). It uses no shape subdivision or external arithmetic assumption. The [optional replay](External/README.md) concerns a different calculation.

## 1. The minimum frame

Use [Normalization](EnclosingTetrahedron/Normalization.lean) to change coordinates so that a least enclosure is $-3P$. Here $P$ has vertices $v_i$ given by the four sign triples with product $+1$. Its vertices are the facet centroids of the enclosure, hence belong to the body. In this frame $|P|=8/3$, $m(K)=72$, and the enclosure ratio is $27/r$ for $r=|K|/|P|$. We need $r\ge229/50$.

Write $h$ for the support function of $K$. The barycentric coordinates of $P$, their complements and the associated normals are

$$
z_i(x)=\frac{1+\langle v_i,x\rangle}{4},\qquad
y_i=1-z_i,\qquad n_i=-v_i/4.
$$

Thus $y_i(x)=3/4+\langle n_i,x\rangle$. The four $y_i$ are nonnegative on $K$ and sum to three. Put $a_i=\max_K y_i$, $A=\sum_i a_i-3$. We have $1\le a_i\le 3$ because $P\subset K$, and normalization gives $3\le A\le r$. In Lean $A$ is `L_param K`.

We repeatedly use [balanced supports](EnclosingTetrahedron/BalancedSupports.lean). If four normals sum to zero and bound the body with total intercept $H$, then

$$
H^3 \ge 432\,|\det(w_0,w_1,w_2)|.
$$

For an invertible triple the bounding tetrahedron has volume $H^3/(6|\det|)$ and the minimum is 72. In the singular case the right hand side vanishes. The absolute determinant of any three $n_i$ is $1/16$, giving the factor $27$ in the formulas below.

## 2. The common inequality for both sets of points

Choose $q_i\in K$ such that $G_{ij}=y_j(q_j)-y_j(q_i)\ge0$. The diagonal is zero, the row sum $S=\sum_j y_j(q_j)-3$ is independent of the row, and $S\le A$. Define

$$
W_{ij}=G_{ij}n_i+G_{ji}n_j,\qquad
\sum_{i,j} h(W_{ij})\le 2r.
$$

The last inequality is the mixed-area step proved in Section 5 below. We count each unordered pair twice. For each row choose $c_i\ge G_{ji}$ for every $j$, an extra tilt $d_i\ge0$, and $s_i=S-c_i+d_i\ge0$. The star at $i$ uses the three normals

$$
c_i n_j+(G_{ij}+d_i/3)n_i \quad(j\ne i)
$$

and the fourth normal $-s_i n_i$. They sum to zero. In the basis formed by the other three $n_j$, the first three rows form a scalar matrix plus a rank-one term. Their absolute determinant in Euclidean coordinates is $c_i^2s_i/16$.

The fourth support is at most $3s_i/4$ because $y_i\ge0$. Each of the other three supports is at most

$$
h(W_{ij})+(c_i-G_{ji})(a_j-3/4)+(d_i/3)(a_i-3/4).
$$

This follows by writing the direction as a sum with the two nonnegative excess coefficients. Consequently any $D_i$ with $D_i^3\le27c_i^2s_i$ is a lower bound on the sum of those four intercepts. Collecting terms in this sum gives

$$
D_i \le \sum_j h(W_{ij})+\frac{3S}{4}
+c_i(A-a_i)+d_i a_i-\sum_j G_{ji}(a_j-3/4).
$$

Sum over $i$. The final double sum is $SA$, since it uses the **row** sums of $G$. We obtain the main inequality of [TiltedGapStars](EnclosingTetrahedron/TiltedGapStars.lean),

$$
2r\ \ge\ S(A-3)+\sum_i\big[c_i(a_i-A)-d_i a_i+D_i\big]. \tag{1}
$$

**Why switch points?** Consider the algebra of (1) at $S=A=3$ and $a_i=3/2$ for all four indices. Using $c_i=a_i$ and $d_i=0$ permits $D_i=9/2$. Each row contributes $9/2-9/4=9/4$, giving $2r\ge9$. This is exactly the factor-six threshold. If another choice of points keeps $S=3$ but permits $c_i=1.2$, then $D_i=4.12$ gives $2r\ge9.28$. A smaller coefficient is worth more than the small reduction in the determinant. The next step is to justify such a choice in the full range where it matters.

## 3. Choosing the contacts

The [case split](EnclosingTetrahedron/Six.lean) has a single switching point $U=783/250=3.132$. At $A\ge229/50$ the conclusion already follows from $A\le r$. In the remaining range we seek $2r\ge229/25=9.16$ in (1). All decimals below are exact rationals.

**Opposite supports when $A\ge U$.** Take $y_i(q_i)=a_i$. Then $S=A$ and $c_i=a_i$ works. At height $x=a_i$ set

$$
T(A,x)=4x+\frac34+\frac{A-3}{2}-x^2+\frac1{25},
\qquad d_i=\max(0,x+0.58-A),\qquad D_i=T(A,x)+d_i x.
$$

Section 4 checks the cube constraint. In (1) the terms $d_i x$ and $x^2$ cancel. Substituting $\sum a_i=A+3$ gives

$$
2r\ge A(A-3)+(4-A)(A+3)+4\left(\frac34+\frac{A-3}{2}+\frac1{25}\right)=9.16.
$$

**Jointly optimized gaps when $A\le U$.** Maximize $\prod_{i\ne j}G_{ij}$ over the compact feasible set. Taking $q_i=-v_i/3$ gives strictly positive gaps, so every maximizing tuple has positive off-diagonal gaps. Differentiating the logarithm along a segment from $q_i$ toward $x\in K$ gives

$$
\sum_{j\ne i}\frac{z_j(x)-z_j(q_j)}{G_{ij}}
-\left(\sum_{j\ne i}\frac1{G_{ji}}\right)(z_i(x)-z_i(q_i))\le 3.
$$

The four left sides sum to zero. The total slack is twelve. In barycentric coordinates their absolute determinant is a sum of 64 reciprocals of cubic monomials, one per directed rooted tree. The minimum volume bounds this sum by $12^3/27=64$. [GapDeterminant](EnclosingTetrahedron/GapDeterminant.lean) expands the determinant and arranges these terms in 16 groups of four. Within each group every directed gap occurs once in the denominator of the product. AM–GM on each group gives $\prod_{i\ne j} G_{ij}\ge1$. The [variational proof](EnclosingTetrahedron/GapProducts.lean) and [change of basis](EnclosingTetrahedron/GapTangent.lean) establish the hypotheses of this calculation.

AM–GM in each row gives $3\le S\le A\le U$. Each gap is at most two. Indeed, if a gap $x$ exceeds two, then the product is at most

$$
x\left(\frac{U-x}{2}\right)^2\left(\frac U3\right)^9
\le 2\left(\frac{U-2}{2}\right)^2\left(\frac U3\right)^9<1
$$

by the [one-entry estimate](EnclosingTetrahedron/GapCap.lean). This gives a useful interval for the determinant calculation. Using two as the coefficient of every star would lose much of the information in the product.

### Sharing the loss among the four columns

Put $s=S-3\in[0,0.132]$. Take $d_i=0$ and $c_i=\max(1.2,\max_j G_{ji})$. A coefficient above $1.2$ is an actual gap, so then $c_i\le a_i$. We will use the penalty

$$
L(c)=\begin{cases}
0 & c\le1.2,\\
(20/19-2/3)c-0.4574 & c>1.2.
\end{cases}
$$

The key step in [GapLoss](EnclosingTetrahedron/GapLoss.lean) is

$$
\sum_i L(c_i)\le 4\left(\frac{20}{19}S-3(1+41/800)\right)
=\frac{63}{3800}+\frac{80}{19}s. \tag{2}
$$

To see why, assign each positive gap $x$ a cost $E(x)=20x/19-1-41/800-\log x$. The tangent to $\log$ at $19/20$ gives $E(x)\ge0$ because $\log(19/20)\le-41/800$. The tangent at $3/2$ and $\log(3/2)\le0.406$ give $E(x)\ge L(x)$ above the baseline. Lean verifies both logarithm estimates using finite sums with explicit remainders. In each column with $c_i>1.2$, count just one gap attaining the maximum, even if several tie. Its cost covers the column loss. The sum of all twelve costs is at most the right side of (2) since the gaps sum to $4S$ and their logarithms sum to at least zero.

Set $B=4.12+0.74s$, $w=0.92-1.75s$ and use

$$
D_i=B+(c_i-1.2)(U-c_i)-w L(c_i).
$$

The contribution $c_i(a_i-A)+D_i$ in (1) is at least $1.2(a_i-A)+B-wL(c_i)$. The difference is $(c_i-1.2)(a_i-c_i+U-A)$, which vanishes at the baseline and is nonnegative above it. Summing and applying (2) now gives

$$
2r\ge9.28+2.96s+(s-0.6)(A-3)
 -w\left(\frac{63}{3800}+\frac{80}{19}s\right).
$$

The coefficient of $A-3$ is negative, so replace $A$ by $U$. Subtracting $9.16$ leaves

$$
\frac{140}{19}s^2-\frac{57203}{76000}s+\frac{2427}{95000}.
$$

This quadratic has positive leading coefficient and negative discriminant. Thus the joint choice also gives $r\ge229/50$, proving $27/r\le1350/229$.

## 4. Checking the determinant bounds

[StarEstimates](EnclosingTetrahedron/StarEstimates.lean) checks each polynomial on a closed interval $[l,u]$ by writing it as a sum of $(x-l)^i(u-x)^{6-i}$ with nonnegative rational coefficients. For a slack polynomial $p$ of degree at most six the coefficients are those of

$$
\frac{(1+t)^6}{(u-l)^6}\,p\left(\frac{l+ut}{1+t}\right).
$$

Lean verifies the expanded identities and the signs directly.

**Jointly optimized gaps.** For fixed $c$, the determinant target $D$ is nonnegative and affine in $s$. Its cube is convex in $s$, while $27c^2(3+s-c)$ is affine. It suffices to check $s=0$ and $s=0.132$. At $c=1.2$ both tests are rational comparisons using $D=B$. For the other branch of $L$ check the slack $27c^2(3+s-c)-D^3$ on the three intervals with endpoints $1.2,1.4,1.6,2$.

**Opposite supports.** At $A=U$ check $27x^2(U-x)-T(U,x)^3$ on the intervals with endpoints $1,1.15,1.5,2.552$. From $2.552$ to $3$ use the tilt that fixes $A-x+d=0.58$. The target $T(A,x)+(x+0.58-A)x$ decreases with $A$ there, so the check at $U$ covers the tilted range.

For the untilted range start at $F=\max(U,x+0.58)$. The initial test holds by the preceding comparisons, since the tilt vanishes at the transition. Up to $A=229/50$ we have $0\le T(F,x)\le3.86x$ and $T(F,x)\le T(A,x)\le4.58x$. Factoring the difference of cubes, its linear factor is $(A-F)/2$ and the quadratic factor is at most $54x^2$. The increase is therefore at most $27x^2(A-F)$, precisely the increase allowed by the determinant bound.

## 5. Measuring the two components of an edge

[EdgeCut](EnclosingTetrahedron/EdgeCut.lean) and [EdgeProjections](EnclosingTetrahedron/EdgeProjections.lean) use a small truncation to recover each component of the mixed area. We give the calculation because a common point of support is essential when the two components are put back together.

First work with polytopes and strict gaps, writing $Q=\operatorname{conv}\{q_i\}$. For unit facet normals $u$ of $P+Q$, the mixed face weights $w(u)\ge0$ satisfy $\sum_u w(u)h_B(u)=3V(P,Q,B)$. Here $V$ denotes mixed volume. Put $\gamma_i(u)=(h_P(u)-\langle u,v_i\rangle)/4$. Then $u=\sum_i\gamma_i(u)(-v_i)$. If three coefficients are positive, the exposed face of $P$ is a point and the weight vanishes.

For $0<t<1/4$ cut $P$ down to $D_t=P\cap\{z_j+t z_i\ge t\}$. The support loss is $4\min(\gamma_i,t\gamma_j)$. Since only finitely many normals occur, for small enough $t$ this is $4t\gamma_j$ wherever $\gamma_i>0$, and zero elsewhere.

Interchange $D_t$ and $Q$ in the mixed volume. The only possible rays of $P+D_t$ are the original four and $-v_j-t v_i$. The ray $-v_j$ exposes just $v_i$ on $D_t$ and carries no mixed weight. For small $t$, the new ray has support on $Q$ equal to $h_Q(-v_j)+t(h_Q(-v_i)-4G_{ji})$, since $q_j$ uniquely maximizes in direction $-v_j$. On the four active rays we can therefore evaluate $h_Q$ by combining the coefficients $\gamma_k$ with the four values $h_Q(-v_k)$, reducing the $j$th value by $4tG_{ji}$. Each coefficient has total mixed weight two for $(P,D_t)$, by translation invariance and $L(D_t)=1$. The change in $3V$ is $8tG_{ji}$. Comparing the two evaluations gives

$$
\sum_{u:\,\gamma_i(u)>0}\gamma_j(u)w(u)=2G_{ji}.
$$

On a two-coefficient arc choose one point of $K$ maximizing in the direction $W_{ij}$ for both components. Summing the two identities bounds $8\sum_{i<j}h(W_{ij})$ by $3V(P,Q,K)\le3|K|$. This proves the required ordered sum bound. For a lower-dimensional hull use $Q+\varepsilon P$ and let $\varepsilon$ decrease to zero. Approximate a general $K$ from outside by polytopes. Finally move each $q_i$ toward $-v_i/3$ and take a limit to include zero gaps, which can occur for the opposite contacts.
