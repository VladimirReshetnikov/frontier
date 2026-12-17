# Section-John Duality, Double-Parallelogram & Coupled-Curvature Reserves, and Improved Upper Bounds for Minimum-Volume Enclosing Tetrahedra

This archive contains the research manuscript (`tetrahedral_john_duality.tex` and compiled `tetrahedral_john_duality.pdf`), deterministic exact-arithmetic C++17 and Python 3 verification suite (`verification/`), and unmodified inherited baseline traversal source (`inherited/`).

## Summary of Main Certified Improvements

Let $K \subset \mathbb{R}^3$ be any compact convex body with nonempty interior, $m(K)$ the minimum volume of an enclosing tetrahedron $T \supset K$, $P \subset K$ the facet-centroid simplex of $T = -3P$, $H(K) = |K|/|P| = 27|K|/m(K) \ge H_P(K) = V(K,K,P)/|P|$, and $v_3 = \sup_K m(K)/|K| = 27 / \inf_K H(K)$.

1. **Improved Unrestricted Global Bound (`+231 * 2^-32` in $H_P$ over *Four Sections*, `+57 * 2^-32` over *Tetrahedral Margins*, `+54 * 2^-32` over *Cyclic Edge-Cones*)**:
   $$H(K) \ge H_P(K) \ge \frac{11059540903}{2147483648} = 5.1500000539239205\ldots, \qquad v_3 \le \frac{57982058496}{11059540903} = 5.2427183917087526\ldots$$
   Certified by combining:
   - **Isotropic Core Masking**: Direct Pass-1-only proof (`tiers_john.cpp`) that $H_P(K) \ge 5.20 > 5.15000006$ unconditionally on $\mathcal{N}(3/64)$ (and $H_P(K) \ge 5.16$ on $\mathcal{N}(7/128)$).
   - **Double Parallelogram Law (`242 * 2^-32` Reserve)**: Applying $(a+b)^2 + (a-b)^2 = 2a^2 + 2b^2$ to both $\Delta D_f$ and $\Delta E_f$ proves $\sum_{f=1}^6 (\Delta E_f)^2 = (\Delta x)^2 + (\Delta y)^2 + (\Delta z)^2$ identically, raising the pointwise lower reserve of `B0_aff` from $230 \cdot 2^{-32}$ to $242 \cdot 2^{-32}$.
   - **Coupled Hessian-Concavity & Directional Sign-Cancellation Exterior Certificate (`exterior_231.cpp`)**: Pure 64/128-bit outward-rounded integer branch-and-bound proof ($36{,}574$ leaves) certifying $\mathcal{U} \ge (R_{\mathrm{FS}} + 231 \cdot 2^{-32}) s$ across $\mathcal{M} \setminus \mathcal{N}(3/64)$.
   - **$140\,\delta$ Partition Minor-Cancellation Certificate (`partitions_140.cpp`)**: Pure 64/128-bit integer branch-and-bound proof across all $65$ surjective partitions combining determinant reserve with $27 \cdot \Delta_{\mathrm{det3}}$ $2\times 2$ minor cancellation, together with a von Neumann trace proof that $p_{ij} > 0$ off the diagonal whenever $\delta \ge 0.48$.
2. **Section-John Duality & Stronger Local Bounds Around $M = I_3$ (`tiers_john.cpp`, `john_cycle_check.py`)**:
   - Proves the division-free cofactor John-contact section floor $x_j(x) \ge -B_j^{\mathrm{John}}(M, t_{\mathrm{hi}})$ for all $x \in K$, raising unconditional local bounds on $\mathcal{N}(1/32)$ ($5.25 \to 5.26$, $v_3 \le 1350/263$), $\mathcal{N}(3/64)$ ($5.16 \to 5.20$, $v_3 \le 135/26$), and $\mathcal{N}(7/128)$ ($H_P \ge 5.16$, $v_3 \le 225/43$), and widening scale-split sub-$5$ ($m(K)/|K| \le 2700/541 < 5$) caps across all seven tiers $0 \le B \le 1/16$.
3. **John-Closed Deformed-Simplex Directed $3$-Cycle Support Inequality (`john_cycle_check.py`)**:
   - Solves $u_0 + u_1 + u_2 + W_k = 0$ in closed form for arbitrary SPD $M$ and skew $r$, yielding $\Delta(u_0,u_1,u_2,W_k) = \mu_0 \mu_1 \mu_2 (1 + \rho_0 \rho_1 \rho_2)$ and eliminating the unknown opposite height $a_k$.
4. **Asymmetric $4$-State Concavity-Split Large-$A$ Sub-$5$ Threshold (`far_asym.cpp`)**:
   - Certifies $H_P(K) \ge 5.40001$ ($m(K)/|K| \le 2700000/540001 < 5$) for all $A \ge \frac{4799}{1250} = 3.8392$ ($\nu \le \frac{3750}{4799}$), improving $3.84$ and $3.8398$.
5. **Sharpened Near-Equal Opposite-Enclosure Stability (`constants_check.py`, `skew.py`)**:
   - Certifies $m(K)/|K| < 5$ ($H(K) > 5.4$) for all $1 - \nu \le \frac{3}{400000} = 7.5 \cdot 10^{-6}$, improving $7.0 \cdot 10^{-6}$ and $7.2 \cdot 10^{-6}$.

## Quick Verification

```bash
bash verification/run_checks.sh 2
bash verification/first.sh 2
sha256sum -c SHA256SUMS
```
