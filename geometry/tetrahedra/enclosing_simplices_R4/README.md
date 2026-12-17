# Minimum-Volume Enclosing Simplices of Convex Bodies in R^4

This archive accompanies the research paper:

> **Minimum-Volume Enclosing Simplices of Convex Bodies in R^4: Joint Gap Products, Common Sections, and 30-Arc Duality**

extending the three-dimensional enclosing-tetrahedra research program (`https://github.com/VladimirReshetnikov/frontier/tree/main/geometry/tetrahedra`) to dimension four.

## Main Results Established

For a compact convex body $K \subset \mathbb{R}^4$ with nonempty interior, let $m_4(K)$ be the minimum 4-volume of a 4-simplex containing $K$, $\rho_4(K) = m_4(K)/|K|$, $v_4 = \sup_{K} \rho_4(K)$, and $v_4^{\mathrm{sym}} = \sup_{K = 2c - K} \rho_4(K)$.

1. **Global Unrestricted Upper Bound (Theorem 1.1, pure pen-and-paper):**
   $$\frac{32}{3} \le v_4 \le \frac{64}{6^{1/4}} = 40.8923586718\ldots \qquad \left(H(K) \ge 4 \cdot 6^{1/4} = 6.2603383203\ldots\right),$$
   improving the classical Chakerian-Kanazawa bound $4^{4-1} = 64$ and removing **43.33%** of the gap $[32/3, 64]$, together with a dimension-universal ($c = 2$) star-slack saving inequality.
2. **Unrestricted Large Opposite-Enclosure Regime (Theorem 1.2, exact 128-bit integer certificate):**
   Whenever the opposite supporting simplex $T^-$ has scale ratio $\nu = (|T|/|T^-|)^{1/4} \le 8/9$ ($A = 4/\nu \ge 9/2$),
   $$\rho_4(K) \le \frac{5120}{169} = 30.2958579882\ldots \qquad \left(H(K) \ge \frac{169}{20} = 8.45\right).$$
3. **Centrally Symmetric Convex Bodies (Theorems 1.3 & 1.4):**
   - Pure 3-line pen-and-paper bound via 30-arc central-symmetry duality and the 5-circulant $C_5(1, 1/2, 1, 0, 0)$:
     $$v_4^{\mathrm{sym}} \le \frac{64\sqrt{5}}{5} = 28.6216701120\ldots \qquad \left(H(K) \ge 4\sqrt{5} = 8.9442719100\ldots\right),$$
     removing **66.33%** of the gap $[32/3, 64]$.
   - Exact zero-floating-point 128-bit integer-certified bound coupling 4D adaptive four-tilts on $V(K,K,P,P)/|P|$ with 30-arc duality on $V(K,K,P,2c-P)/|P|$:
     $$\frac{32}{3} \le v_4^{\mathrm{sym}} \le \frac{12800}{489} = 26.1758691207\ldots \qquad \left(H(K) \ge \frac{489}{50} = 9.78\right),$$
     removing **70.92%** of the gap $[32/3, 64]$.
4. **Equal Opposite-Enclosure Bound Without Central Symmetry (Theorem 1.5, pure analytic AM-GM):**
   Whenever $|T^-| = |T|$ ($\nu = 1$), $\rho_4(K) < \frac{51200}{1627} = 31.4689612784\ldots$ ($H_2(K) > 1627/200 = 8.135$).
5. **Lower Bounds, 6D Minimizer Moduli, Product Rigidity, and Concrete Benchmarks (Theorems 1.6-1.8):**
   - **4-Parallelotopes:** $\rho_4([0,1]^4) = 32/3$, with an explicit 6-parameter continuous family $S(a,b,c,d,e,f)$ of pairwise $B_4$-inequivalent minimal enclosing 4-simplices of $[-1,1]^4$ of volume $512/3$.
   - **4D Prisms:** $m_4(A \times I) \le \frac{64}{27}|I|m_3(A)$, yielding $\rho_4(A \times I) \le \frac{137438953472}{11059540903} \approx 12.427184$ unconditionally, $\rho_4(A \times I) \le \frac{128000}{10997} \approx 11.639538$ under central symmetry, and $\rho_4(B \times I_1 \times I_2) \le 32/3$ with equality iff $B$ is a parallelogram.
   - **$2 \times 2$ Cartesian Products:** $\rho_4(A \times B) \le \frac{8}{3}\rho_2(A)\rho_2(B) \le \frac{32}{3}$ for all planar convex bodies $A, B \subset \mathbb{R}^2$, with equality $\rho_4(A \times B) = 32/3$ iff $A \times B$ is a 4-parallelotope.
   - **Ellipsoids, 16-Cell, Cones, and $\ell_p^4$ Balls:** $\rho_4(B_2^4) = \frac{100\sqrt{5}}{3\pi^2} \approx 7.552035$ (unique regular circumscribed 4-simplex), $\frac{3125}{768} \le \rho_4(B_1^4) \le \frac{81}{16}$, $\rho_4(\mathrm{Cone}(A)) \le \rho_3(A)$, and $\rho_4(B_p^4) < \frac{32}{3}$ strictly for all $1 \le p < \infty$.

## Archive Contents

- `enclosing_simplices_R4.tex` — Complete, self-contained LaTeX manuscript (25 pages, 3 TikZ figures, 3 tables).
- `enclosing_simplices_R4.pdf` — Compiled PDF manuscript.
- `README.md` — Summary of theorems, archive contents, and reproduction instructions.
- `SHA256SUMS` — SHA-256 checksums of all included files.
- `verification/verify_certificates_R4.cpp` — Standalone zero-floating-point ISO C++17 exact 128-bit integer verifier for Theorems 1.2, 1.4, and 1.5 (~1.3s runtime).
- `verification/verify_identities_and_benchmarks.py` — Independent Python/NumPy/SciPy verification suite for all algebraic identities, moduli families, and 4D convex-body benchmarks.
- `verification/certificate_output.txt` — Captured verification log.

## Reproducing PDF Compilation and Exact Certificates

```bash
# 1. Compile and execute exact 128-bit integer C++17 certificates
g++ -O3 -std=c++17 -Wall -Wextra verification/verify_certificates_R4.cpp -o verify_certificates_R4
./verify_certificates_R4

# 2. Run analytic identity and 4D benchmark verification suite
python3 verification/verify_identities_and_benchmarks.py

# 3. Compile manuscript
pdflatex enclosing_simplices_R4.tex
pdflatex enclosing_simplices_R4.tex
```
