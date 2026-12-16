# Proof Audit and Dependency Ledger

## Logical Chain to Theorem 1.1 (`m(K) < (5625/643)|K|`)

1. **Existence, Facet-Centroid Contact, and Normalization (Section 2)**:
   - *Lemma 2.1* proves attainment of $m(K)$ by compactness and proves every facet centroid of a minimizing tetrahedron $S$ belongs to $K$ by first-order single-facet tilting.
   - *Lemma 2.2* gives the exact volume $H^3/(6D)$ of any four-halfspace supporting tetrahedron with zero-sum facet normals.
   - *Affine normalization (Equations (2)–(6))* maps the contact simplex $P$ to $\operatorname{conv}\{v_1, v_2, v_3, v_4\}$ ($|P| = 8/3$, $S = -3P$, $m(K) = 72 = 27|P|$), yielding $3 \le L = V(P, P, K)/|P| \le r = |K|/|P|$ and $\tau(K) = 27/r$.
   - *Lemma 2.3* computes the exact mixed volumes $V(P, -P, K)/|P| = B$, $V(P, -W_i(0), K)/|P|$, and $V(P, W_i(0), K)/|P|$ via explicit Minkowski-sum facet areas of $P - P$ and $P \pm W_1(0)$, and verifies their four-star averages $L + B$ and $\frac{3}{2}L + \frac{1}{2}B$. Certified independently by exact rational polytope enumeration in `verify.py` (Check 1).

2. **Normal-Skeleton Mixed-Volume Localization (Section 3)**:
   - *Lemma 3.1* proves that $\widetilde{\mathcal{N}}_1(P) \setminus \{0\}$ consists precisely of rays $\rho u_{ab}(t) = \rho[(1-t)(-v_a) + t(-v_b)]$ ($t \in [0, 1]$, $\{a, b\} \subset \{1, 2, 3, 4\}$), on which $P$ has sorted inner products $(-a_P, a_P - 2c_P, c_P, c_P)$ ($c_P = 1$, $a_P = 1 + 2|1-2t| \in [1, 3]$).
   - *Theorem 3.2* proves $h_A(u) \le \langle u, w \rangle + h_B(u)$ on $\widetilde{\mathcal{N}}_1(P) \implies V(P, K, A) \le V(P, K, B)$ by expanding facet areas of $P + \varepsilon K_m$ for polytopes $K_m \to K$ (noting singleton support faces $\{v_i\}$ outside $\widetilde{\mathcal{N}}_1(P)$ have zero mixed area) and passing to Hausdorff limits.

3. **Tilted-Star Barycentric Cap and Opposite-Enclosure Bounds (Section 4)**:
   - *Lemma 4.1* establishes the tilted star enclosures $T_i(\alpha)$, $H_i(\alpha) \ge [432(1-3\alpha)]^{1/3}$, and individual/average support budgets.
   - *Lemma 4.2* proves $d_i = \sum_{j \ne i} b_{ij} \ge 2a_i - 1$ using $\sum_{m=1}^4 z_m(x^*) = 1$ at a minimizer $z_i(x^*) = -a_i$.
   - *Proposition 4.4* sums $H_k(\alpha_0) \ge h_{\mathrm{cap}}$ over $k \ne i$ and applies Lemma 4.2 to cap $y_i(x) \le (1 + a_{\max}(L, B; \alpha_0))/L$ on $T$.
   - *Lemma 4.5*, *Proposition 4.6*, and *Proposition 4.7* prove the shifted intercept inequality, the strictly decreasing baseline comparison $F_{b_0}(L)$, and the barycentric-capped opposite-enclosure bound $r \ge L(\lambda B - cL)$ via Theorem 3.2.

4. **Linearized Unnormalized Four-Star Averaging (Section 5)**:
   - *Theorem 5.1* unnormalizes Lemma 4.5 on $T_i(\alpha) = t_i + \frac{H_i(\alpha)}{4} W_i(\alpha)$, cancelling $H_i(\alpha)$ inside the cube root so $H_i(\alpha)$ enters purely linearly for all $H_i(\alpha) \ge H_*(\alpha)$ with zero upper-bound restriction.
   - *Lemma 5.2* reduces $\widetilde{\mathcal{N}}_1(P)$ by tetrahedral symmetry to two edge orbits ($u_{34}(t)$ for $t \in [0, 1/2]$ and $u_{12}(t)$ for $t \in [0, 1]$), partitions them at the exact vertex-order switch points $t_{\mathrm{inc}} = 107/223$, $t = 1/2$, and $t_{\mathrm{opp}} = 125/241$ into five affine subintervals, and certifies concavity of $\mathcal{G}_1$ and $\mathcal{G}_1 > \mathcal{L}_1$ at all seven rational breakpoints (`verify.py`, Check 2).
   - *Theorem 5.3* applies Theorem 3.2 and averages over $i = 1, 2, 3, 4$ to obtain $r \ge \Phi(L, B)$ with $\partial^2 \Phi / \partial B^2 < 0$ and $\partial^2 \Phi / \partial L^2 < 0$ (`verify.py`, Check 3).

5. **Finite Rational Contradiction Certificate for $r \le R_* = 1929/625$ (Section 6)**:
   - Step 1 (`verify.py`, Check 4): $\alpha_{\mathrm{base}} = 19/250$ forces $B > 4.6168$.
   - Step 2 (`verify.py`, Check 5): Baseline monotonicity excludes $L \in [3, 3.0670]$.
   - Steps 3–4 (`verify.py`, Checks 6–7): On $I_1 = [3.0670, 3.0815]$ and $I_2 = [3.0815, 3.0864]$, baseline and tilted-cap opposite-enclosure bounds force $B < 4.7316$ on $I_1$ and $B < 4.7759$ on $I_2$, while four-corner checks of $\Phi(L, B) > R_*$ exclude $I_1 \times [4.6168, 4.7316]$ (minimum margin $+0.177708$) and $I_2 \times [4.6168, 4.7759]$ (minimum margin $+30106024647/20000000000000 \approx +0.0015053$).

6. **Lower Endpoint $9/2$ (Section 7)**:
   - *Lemma 7.1* and *Theorem 7.2* give a self-contained root-decomposition determinant proof that every parallelepiped $C \subset \mathbb{R}^3$ satisfies $m(C) = \frac{9}{2}|C|$.

## Audit Safeguards Confirmed

- Zero floating-point arithmetic in `verify.py` (`fractions.Fraction` throughout).
- Zero directional sampling meshes: every inequality on $\widetilde{\mathcal{N}}_1(P)$ is proved continuously on exact affine subintervals by concavity of the geometric mean of positive affine functions.
- Every support-function inequality passed to Theorem 3.2 uses nonnegative Minkowski weights so both sides are genuine support functions of compact convex sets.
