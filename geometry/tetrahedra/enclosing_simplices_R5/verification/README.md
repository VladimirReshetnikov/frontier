# Checking the five-dimensional enclosing simplex bounds

[Paper guide](../README.md) · [Paper PDF](../enclosing_simplices_R5.pdf) · [LaTeX](../enclosing_simplices_R5.tex)

## Unrestricted bound in Theorem 4.4

Run the [integer interval proof](verify_reflection.py) here with Python 3.10 or later and assertions enabled.

```console
python -B verify_reflection.py
```

The script proves the scalar comparisons on [pages 18–20](../enclosing_simplices_R5.pdf#page=18) using outward rounding to multiples of $10^{-18}$. It needs only the standard library. The final line should read `H > 313/25 and ratio < 78125/313`. The 132 scale intervals, 4,970 curvature checks and 25,497 projection checks are generated afresh. In `pairs`, the variable `u` represents $q$ in the paper. The proof that these inequalities suffice is in the manuscript.

The programs and log below accompany the analytic envelope, special cases and other identities. They are independent of the interval proof. Numerical tests provide consistency checks only.

## Exact zero-FPU integer verifier (`verify_certificates_R5.cpp`)

Build [`verify_certificates_R5.cpp`](verify_certificates_R5.cpp) with any C++17 compiler supporting signed 128-bit integers (`__int128`). All floating-point operations are absent from the source code; compile with signed-integer-overflow trapping enabled as follows.

```sh
g++ -std=c++17 -O3 -Wall -Wextra -Werror -fsanitize=signed-integer-overflow -fno-sanitize-recover=all verify_certificates_R5.cpp -o verify5
./verify5
```

The [archived transcript](certificate_output.txt) records the original delivery. Its line 7 gives an incorrect decimal for $625/24^{1/5}$. Use the bound below. Part 1B checks the sign change again on $(0.8872361603,0.8872361604)$ with powers rounded outwards at scale $10^{12}$. The two compile-time tests accept $12.422159$ and reject $12.422160$ as lower thresholds for the envelope.

- **Part 1 (Exact integer polynomial & combinatorial certificates)** verifies:
  - **1A (`30`-gap bound):** $5 \cdot 24^{1/5} \in (9.440875, 9.440876)$ and $v_5 \le 625 / 24^{1/5} < 331.007451$.
  - **1B (Global unrestricted envelope):** Exact integer sign change of $P_{10}(s) = 48 s^{10} - 40 s^6 - 54 s^5 - 15 s + 48$ isolating $s_* \in (0.887236, 0.887237)$ and certifying $\Psi_{\mathrm{opt}}(s) > 12\,422\,159 / 10^6$ across the entire interval, hence $v_5 \le 3\,125\,000\,000 / 12\,422\,159 < 251.566576$.
  - **1C (Large opposite-enclosure thresholds):** Exact fifth-power brackets for $\Psi_0(7) = 15\cdot 80^{1/5} - 23 > 13.033733$ ($\nu \le 5/7 \implies \rho_5 < 239.762469$) and $\Psi_0(10) = \frac{75}{2}\cdot 3^{1/5} - \frac{125}{4} > 15.464910$ ($\nu \le 1/2 \implies \rho_5 < 202.070364$).
  - **1D (Equal opposite-enclosure quintic root):** Exact integer sign change of $(5 - r)^4(5 - 3r) - 768 = 0$ isolating $r_* \in (0.824491, 0.824492)$ and certifying $25 - 15 r_*^2 > 7401/500$ ($\rho_5 < 211.1031$).
  - **1E (Self-dual atomic $20$-triple theorem for $v_5^{\mathrm{sym}}$):** Exhaustively enumerates all $7{,}570$ two-regular directed graphs on $6$ vertices (out-degree $2$, in-degree $2$), confirming that the maximum triple-sum determinant is sharply $|\det_n| = 3$ (attained by directed $3$-cycle perfect-matching triples) and certifying $H_{1,2}(K) \ge \frac{50}{3}\cdot 3^{1/5} \in (20.762182, 20.762183)$ and $v_5^{\mathrm{sym}} \le \frac{375}{2\cdot 3^{1/5}} < 150.514044$.
  - **1F ($5$-orthoplex $B_1^5$ primal & polar determinants):** Evaluates $|\det(U_{\mathrm{orth5}})| = 7776 = 6^5$ via exact Bareiss integer elimination (certifying $\rho_5(B_1^5) \le (5/3)^5 = 3125/243$) and exhaustively checks all $169{,}911$ ordered $5$-subsets of $\{0,1\}^5\setminus\{0\}$ to verify $|\det M| \le 5$ ($|\det H_6| \le 160$, certifying $\rho_5(B_1^5) \ge 729/80 = 9.1125$).
- **Part 2 ($6\mathrm{D}$ separately-concave Pentagon + Five-Tilts branch-and-bound for $H_2^{\mathrm{sym}}$)** traverses $11{,}037$ dyadic tree nodes ($1{,}910$ pruned as infeasible, $3{,}609$ certified leaves, maximum depth $30$ at grid scale $G = 65536$) in pure `__int128` arithmetic to certify $H_2^{\mathrm{sym}}(K) \ge 15$ ($\rho_5 \le 625/3$), demonstrating both the planar pentagon gain over the equal-opposite $14.8032$ saddle and why passing from $H_2$ to the self-dual functional $H_{1,2}$ is essential in dimension $5$.

## Numerical and algebraic consistency checks (Python / NumPy / SciPy)

Run the two standalone Python scripts with assertions enabled:

```sh
python3 verify_identities_and_benchmarks_R5.py
python3 verify_H3_and_60arcs_R5.py
```

- [`verify_identities_and_benchmarks_R5.py`](verify_identities_and_benchmarks_R5.py) verifies the $\mathfrak{so}(5)$ Hodge–Pfaffian determinant identity $\det(B^{-1}+\Omega)$, the tight-frame $e_2(B)$ identity and Frobenius norm $\|(n_j-n_i)n_j^{\mathsf{T}} - \frac{1}{5}I_5\|_F^2 = 22/15$, pointwise nonnegativity of the tilted envelope $D_\kappa(A,z) \ge 0$ for $\kappa \in [0, 0.17]$, the universal $4$-witness bilinear missing-area inequality across $5{,}000$ random configurations, the equal-opposite saddle $25 - 15 r_*^2$, the Euclidean $5$-ball mixed-volume ceilings (including the Gaussian orthant solid-angle integral $\alpha_4 = \mathbb{E}[\Phi(Z/\sqrt{2})^4]$), and the three-interval strict sub-cube law $\rho_5(B_p^5) < 625/24$ for $1 \le p < \infty$.
- [`verify_H3_and_60arcs_R5.py`](verify_H3_and_60arcs_R5.py) tests the exact $H_2$ and $H_3$ core-deficit missing-volume identities, the atomic identities $H_{1,2}(K) = 10 + \sum_{|T|=3}\tau_T$ and $H_{1,3}(K) = 5 + \sum_{|S|=4}\eta_S$, the $60$-arc Dirichlet–Stieltjes energy identity for $H_{2,2}(K) = V(K,K,P,Q,Q)/|P|$, the arc self-duality relation $f_{ijk;p}(\theta) - g_{lm;p}(1-\theta) = \frac{\theta}{3} + D_i + D_j + D_k + \theta D_p$, and the Coupled Vertex-Jump Bhatia–Davis lower bound against numerical five-dimensional polytope mixed volumes extracted via `scipy.spatial.ConvexHull`.

The Python scripts serve as independent algebraic and numerical consistency checks; no proof in the paper relies on floating-point outputs.
