# How two sets of contacts give an enclosure factor below six

[Lean project](README.md) · [Module guide](EnclosingTetrahedron/README.md) · [Final theorem](EnclosingTetrahedron/Six.lean) · [Tetrahedra survey](../tetrahedra-overview.pdf)

Let $K$ be a compact convex body with interior in three-dimensional Euclidean space. Write $m(K)$ for the minimum volume of a tetrahedron containing it. The theorem `enclosing_tetrahedron_bound_gap_stars` gives

$$
m(K)\le \frac{6750}{1129}|K| \qquad (6750/1129 \simeq 5.97874).
$$

The useful freedom is **which four points of the body to measure**. Opposite supports give an exact row sum, but one gap can be too large for a useful determinant bound. A second set of points, chosen by maximizing the product of all twelve gaps, sacrifices that exact sum and controls the largest entry. Both sets can be used with the same four tilted tetrahedra.

The argument starts from the minimum frame of [T09](../tetrahedral_star_contacts/star_contacts.tex), uses the joint optimization of [T37](../tetrahedral_gap_products/tetrahedral_gap_products.tex) and takes the reversed support coordinates used in [T55](../tetrahedral_four_sections_2026-12-15/tetrahedral_four_sections.tex). It uses no shape subdivision or external arithmetic assumption. The [optional replay](External/README.md) concerns a different calculation.

## 1. The minimum frame

Use [Normalization](EnclosingTetrahedron/Normalization.lean) to change coordinates so that a least enclosure is $-3P$. Here $P$ has vertices $v_i$ given by the four sign triples with product $+1$. Its vertices are the facet centroids of the enclosure, hence belong to the body. In this frame $|P|=8/3$, $m(K)=72$, and the enclosure ratio is $27/r$ for $r=|K|/|P|$. We need $r\ge1129/250$.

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

**Why switch points?** Consider the algebra of (1) at $S=A=3$ and $a_i=3/2$ for all four indices. Using $c_i=a_i$ and $d_i=0$ permits $D_i=9/2$. Each row contributes $9/2-9/4=9/4$, giving $2r\ge9$. This is exactly the factor-six threshold. If another choice of points keeps $S=3$ but permits $c_i=27/20$, even $D_i=108/25$ gives $2r\ge9.18$. A smaller coefficient is worth more than the small reduction in the determinant. The next step is to justify such a choice in the full range where it matters.

## 3. Choosing the contacts

The [case split](EnclosingTetrahedron/Six.lean) uses $U=151/50$, $V=25/8$ and $b=11/5$. If $A\ge1129/250$, the inequality $A\le r$ already suffices.

**Opposite supports.** Suppose $A\ge U$ and either all $a_i\le b$ or $A\ge V$. Choose $y_i(q_i)=a_i$. Then $S=A$ and $c_i=a_i$ works. Define

$$
T(A,x)=4x+\frac34+\frac{A-3}{2}-x^2+\frac1{125}.
$$

For $x=a_i$ take $d_i=0$ when $x\le b$, and otherwise $\max(0,x+2/3-A)$. Set $D_i=T(A,x)+d_ix$. Section 4 verifies the cube constraint. The terms $d_i x$ and $x^2$ now cancel in (1). Substitution of $\sum a_i=A+3$ gives $2r\ge9+4/125=1129/125$.

**Jointly optimized gaps.** In all remaining cases $A\le V$. Maximize $\prod_{i\ne j}G_{ij}$ over the compact feasible set. Taking $q_i=-v_i/3$ gives strictly positive gaps, so every maximizing tuple has positive off-diagonal gaps. Differentiating the logarithm along a segment from $q_i$ toward $x\in K$ gives

$$
\sum_{j\ne i}\frac{z_j(x)-z_j(q_j)}{G_{ij}}
-\left(\sum_{j\ne i}\frac1{G_{ji}}\right)(z_i(x)-z_i(q_i))\le 3.
$$

The four left sides sum to zero. The total slack is twelve. In barycentric coordinates their absolute determinant is a sum of 64 reciprocals of cubic monomials, one per directed rooted tree. The minimum volume bounds this sum by $12^3/27=64$. [GapDeterminant](EnclosingTetrahedron/GapDeterminant.lean) expands the determinant and arranges these terms in 16 groups of four. Within each group every directed gap occurs once in the denominator of the product. AM–GM on each group gives $\prod_{i\ne j} G_{ij}\ge1$. The [variational proof](EnclosingTetrahedron/GapProducts.lean) and [change of basis](EnclosingTetrahedron/GapTangent.lean) establish the hypotheses of this calculation.

AM–GM in each row gives $S\ge3$. If $S\le L$ and some entry exceeds $C\ge L/3$, then the product is at most

$$
C\left(\frac{L-C}{2}\right)^2\left(\frac L3\right)^9.
$$

Indeed, $x(L-x)^2$ decreases for $L/3\le x\le L$. The displayed bound is strictly below one at both $(L,C)=(151/50,27/20)$ and $(25/8,39/20)$. This is the [entry cap](EnclosingTetrahedron/GapCap.lean) that makes the switch of contacts useful.

* If $S\le U$, take every $c_i=27/20$, $d_i=0$, $D_i=108/25$. The cube test holds at $S=3$ and improves with $S$. The right side of (1) is at least $12.33-1.05A\ge9.04875$.
* If $S>U$, then $A\ge S>U$, so failure of the opposite-support case supplies $a_k>b$ for some $k$. Set $c_i=\min(a_i,39/20)$, $d_i=0$. Use $D_i=T(U,a_i)$ when $a_i\le39/20$, and $D_i=239/50$ otherwise. The first cube test follows from Section 4 and the second by substitution at $S=U$. Each summand in (1) is at least $a_i+3/4-(A-3)c_i$, with a further gain of at least $27/100$ at $k$. Since $\sum c_i\le A+3-1/4$, (1) gives
  $2r\ge9+27/100-(A-3)(\sum c_i-S-1)\ge9+27/100-15/64>9.032$.

## 4. Verifying the tilt

[StarEstimates](EnclosingTetrahedron/StarEstimates.lean) uses polynomial inequalities with exact rational coefficients. The decimals below are terminating rationals.

For $1\le x\le b$ start at $A=U$ and put $t=x-3/2$. Expanding $27x^2(U-x)-T(U,x)^3$ gives

$$
t^2 Q(t)+1.133028t+0.117120168,\qquad
Q(t)=t^4-(3t+10.554)t^2-0.892t+7.722972.
$$

On $[-0.5,0]$ the quartic is at least five, and completing the square proves positivity. On $[0,0.7]$ the quartic is nonnegative by bounding $t$ and $t^2$ separately.

**The large-height end.** For $x\ge b$, $A\ge V$ and $A\le x+2/3$, the tilt fixes $s_i=2/3$. Here $T(A,x)+(x+2/3-A)x\le37x/24+33/40$. The cube is at most $18x^2$ on $[b,3]$ because

$$
18x^2-\left(\frac{37x}{24}+\frac{33}{40}\right)^3
=\frac{971}{8000}+\frac{3-x}{345600}(1266325x^2-388860x-78669).
$$

**The transition.** For $b\le x\le B_0=59/24$, the untilted test at $A=V$ uses $0\le T(V,x)\le17/3-2x/5\le24/5$. Bound its cube by $(24/5)^2(17/3-2x/5)$. At $B_0$ this upper bound is $107.904$. It increases by $9.216(B_0-x)$ as $x$ decreases. In comparison,

$$
27x^2(V-x)=108.78125+27(B_0-x)(x^2-2x/3-59/36).
$$

The quadratic factor is at least one. This proves the required comparison throughout the transition.

Finally, propagate any of these untilted tests from $B=U,V$ or $x+2/3$ to $B\le A\le1129/250$ as appropriate. The increment in $T$ is $(A-B)/2$. With $0\le T(B,x)\le19x/5$ and $T(A,x)\le23x/5$, the sum of the three quadratic terms in the difference of cubes is at most $54x^2$. Thus the cube increases by at most $27x^2(A-B)$, exactly the increase allowed on the right.

## 5. Measuring the two components of an edge

[EdgeCut](EnclosingTetrahedron/EdgeCut.lean) and [EdgeProjections](EnclosingTetrahedron/EdgeProjections.lean) use a small truncation to recover each component of the mixed area. We give the calculation because a common point of support is essential when the two components are put back together.

First work with polytopes and strict gaps, writing $Q=\operatorname{conv}\{q_i\}$. For unit facet normals $u$ of $P+Q$, the mixed face weights $w(u)\ge0$ satisfy $\sum_u w(u)h_B(u)=3V(P,Q,B)$. Here $V$ denotes mixed volume. Put $\gamma_i(u)=(h_P(u)-\langle u,v_i\rangle)/4$. Then $u=\sum_i\gamma_i(u)(-v_i)$. If three coefficients are positive, the exposed face of $P$ is a point and the weight vanishes.

For $0<t<1/4$ cut $P$ down to $D_t=P\cap\{z_j+t z_i\ge t\}$. The support loss is $4\min(\gamma_i,t\gamma_j)$. Since only finitely many normals occur, for small enough $t$ this is $4t\gamma_j$ wherever $\gamma_i>0$, and zero elsewhere.

Interchange $D_t$ and $Q$ in the mixed volume. The only possible rays of $P+D_t$ are the original four and $-v_j-t v_i$. The ray $-v_j$ exposes just $v_i$ on $D_t$ and carries no mixed weight. For small $t$, the new ray has support on $Q$ equal to $h_Q(-v_j)+t(h_Q(-v_i)-4G_{ji})$, since $q_j$ uniquely maximizes in direction $-v_j$. On the four active rays we can therefore evaluate $h_Q$ by combining the coefficients $\gamma_k$ with the four values $h_Q(-v_k)$, reducing the $j$th value by $4tG_{ji}$. Each coefficient has total mixed weight two for $(P,D_t)$, by translation invariance and $L(D_t)=1$. The change in $3V$ is $8tG_{ji}$. Comparing the two evaluations gives

$$
\sum_{u:\,\gamma_i(u)>0}\gamma_j(u)w(u)=2G_{ji}.
$$

On a two-coefficient arc choose one point of $K$ maximizing in the direction $W_{ij}$ for both components. Summing the two identities bounds $8\sum_{i<j}h(W_{ij})$ by $3V(P,Q,K)\le3|K|$. This proves the required ordered sum bound. For a lower-dimensional hull use $Q+\varepsilon P$ and let $\varepsilon$ decrease to zero. Approximate a general $K$ from outside by polytopes. Finally move each $q_i$ toward $-v_i/3$ and take a limit to include zero gaps, which can occur for the opposite contacts.
