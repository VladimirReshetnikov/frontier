# Tilted Reflected-Star Inequalities, Mixed-Volume Ceilings, and a Bound of 360/61 for Enclosing Tetrahedra

Self-contained LaTeX manuscript, compiled PDF, and exact fixed-point / rational verification suite for the three-dimensional enclosing tetrahedron volume-ratio problem ($v_* = \sup_{K \subset \mathbb{R}^3} m(K)/|K|$).

## Summary of Main Results

1. **Unrestricted global upper bound ($v_* \le 360/61$):**
   $$\frac{9}{2} \;\le\; v_* \;\le\; \frac{360}{61} \;=\; 5.901639344262295\ldots \qquad \left(R = \frac{183}{40} = 4.575\right),$$
   improving the prior bound $1125/188 \approx 5.984043$ ($R = 564/125 = 4.512$) by adjoining the four reflected contact normals $w_m = (B^{-1} + \Omega)n_m$ paired against outer-facet-tilted opposite edge normals $\widetilde{U}_{jk}^{(m)}(\beta) = U_{jk} + \beta(-n_i)$ at $\beta = 3/14$, with exact linear-quadratic polynomial isolation and trace-deviator spectral control across the skew-symmetry determinant ellipsoid $\tilde{\omega}^{\mathsf{T}} M^{-1} \tilde{\omega} \le \lambda^3 - \delta^{-1}$. The target $R = 4.575$ strictly exceeds both the anisotropic diagonal obstruction $L(t_0) \approx 4.512163$ and the untilted isotropic barrier $6\sqrt[3]{2} - 3 \approx 4.559526$, certified exhaustively in 5D $2^{-32}$ fixed-point arithmetic across $6{,}596{,}975$ nodes ($3{,}298{,}488$ leaves, maximum depth $45$).

2. **Two-simplex mixed-volume ceilings ($3\sqrt{3} < 6$ and $H_* \approx 4.642334$):**
   - On the Euclidean ball $B_2^3(0, \sqrt{3}/2)$, $m(B_2^3) = 9$ and *both* the twelve-gap-product maximizer $Q_{\mathrm{gap}}$ and the positive-definite determinant maximizer $Q_{\mathrm{refl}}$ equal $-P$, yielding $V(B_2^3, P, -P)/|P| = 3\sqrt{3} \approx 5.196152 < 6$. Thus no proof bounding $|K|/|P|$ via $V(K, P, Q)/|P|$ can ever prove $v_* < 3\sqrt{3}$, let alone $9/2$.
   - On the 14-ray isotropic cone, the optimal tilt $\beta_* = 1 - z_*/3 \approx 0.2148995$ ($s_* = 1 + \beta_* = 2 - z_*/3$, $z_* = (\sqrt{2}+1)^{2/3} + (\sqrt{2}-1)^{2/3}$) achieves the exact barrier $H_* = 3\big((\sqrt{2}+1)^{4/3} + (\sqrt{2}-1)^{4/3} - 2\big) \approx 4.64233402$ ($27/H_* \approx 5.81603992$) on the 24-vertex truncated regular octahedron $K_{14}(c_*)$.

3. **Two-stage 14-point inscribed-hull escape ($> 6$, sharp at the cube):**
   Passing to $U_2 = \operatorname{conv}(P \cup Q \cup \{p_e : e \in \mathcal{E}\}) \subseteq K$ yields $V(B_2^3, U_2, U_2)/|P| = 3\sqrt{15 - 6\sqrt{3}} \approx 6.439663 > 6$ and $V(K_{14}(c_*), U_2, U_2)/|P| = -12 c_*^2 + 30 c_* - 9 \approx 7.027915 > 6$, while holding with exact equality $= 6$ on parallelepipeds.

4. **Extremal contact-hull structure and trapezoid projections:**
   Every global maximizer $K_* \subset \mathbb{R}^d$ equals the closed convex hull of its contacts with $\mathcal{S}_{\min}(K_*)$, and every 3D convex body admitting a trapezoid projection of parallel-side ratio $a \in [0, (\sqrt{3}-1)/2] \cup \{1\}$ satisfies the sharp bound $m(K) \le \frac{9}{2}|K|$.

   The finite-family corollary of Theorem 4 does not apply to the cube. [Proposition 8 in *Barriers and further inequalities*](../tetrahedral_barriers/tetrahedral_barriers.pdf#page=6) constructs a two-parameter family of its minimum-volume enclosing tetrahedra.

## Contents

- `tetrahedral_tilted_reflections.tex` — Self-contained LaTeX source (standard TeX Live packages + TikZ).
- `tetrahedral_tilted_reflections.pdf` — Compiled 16-page PDF manuscript.
- `verification/verify.cpp` — Exhaustive C++17 / OpenMP 5D fixed-point verifier (`int64_t` in units $2^{-32}$, `__int128_t` intermediates, runtime assertions).
- `verification/replay.py` — Pure-Python 3.10+ (standard library only, zero floats) rational cross-checker over the $2^{-64}$ dyadic grid.
- `verification/obstructions.py` — Pure-Python 3.10+ (standard library only) rational interval checker for all theoretical ceilings, escapes, and trapezoid bounds.
- `verification/run.sh` — POSIX shell runner compiling `verify.cpp` with `-fsanitize=undefined` and executing the full verification suite.
- `verification/samples.txt` — $1{,}217$ deterministically sampled leaf certificates from the exhaustive proof.
- `verification/verification.txt`, `verification/replay.txt`, `verification/obstructions.txt` — Reference terminal outputs.
- `SHA256SUMS` — SHA-256 checksums of all archived files.

## Reproduction

```sh
sha256sum -c SHA256SUMS
cd verification
python3 replay.py samples.txt
python3 obstructions.py
sh run.sh 8 new_samples.txt
```
