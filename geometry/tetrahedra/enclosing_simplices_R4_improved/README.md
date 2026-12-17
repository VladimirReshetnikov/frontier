# Improved Bounds and Exact Product Rigidity for Minimum-Volume Enclosing Simplices of Convex Bodies in R^4

This archive contains the complete LaTeX manuscript, compiled PDF monograph, and standalone zero-floating-point C++17 and Python verification suite improving the upper bounds on the minimum-volume enclosing 4-simplex ratio

    rho_4(K) := m_4(K) / |K| = 256 / H(K),    v_4 := sup_{K subset R^4} rho_4(K),    v_4^{sym} := sup_{K = 2c - K} rho_4(K),

and resolving the open lower-bound problem for prisms `A x I` and cones `conv(A U {p})` across all dimensions `d >= 2`.

## Summary of Main Improvements Over Initial R^4 Baseline

| Regime / Class in R^4 | Proof Method | Initial R^4 Bound | Improved Bound (This Paper) | Gap [32/3, 64] Removed |
| :--- | :--- | ---: | ---: | ---: |
| All convex bodies (`v_4`, Theorem 1.1) | Pure analytic | `40.892359` | **`31.466026`** (`H >= 8.135759`) | **`60.99%`** |
| Large opposite `nu <= 8/9` (Theorem 1.2(1)) | Pure analytic | `30.295858` (cert.) | **`30.175635`** (`H >= 8.483666`) | **`63.42%`** |
| Large opposite `nu <= 4/5` (Theorem 1.2(2)) | Pure analytic | --- | **`28.813871`** (`H >= 8.884610`) | **`65.97%`** |
| Equal opposite `|T^-| = |T|` (Theorem 1.3(1)) | Pure analytic | `31.468961` | **`26.081540`** (`H >= 16 - 10 r_*^2`) | **`71.10%`** |
| Centrally symmetric (`v_4^{sym}`, Theorem 1.4(1)) | Pure analytic | `28.621670` | **`26.081540`** (`H >= 9.815371`) | **`71.10%`** |
| Centrally symmetric (`v_4^{sym}`, Theorem 1.4(2)) | Exact 128-bit int | `26.175869` | **`6400/247 = 25.910931`** (`H >= 9.88`) | **`71.42%`** |
| All `d`-prisms `A x I` (Theorem 1.5) | Exact `A_d` root proof | `<= (64/27) rho_3(A)` | **`= (d/(d-1))^{d-1} rho_{d-1}(A)` (Exact)** | Resolves Open Prob. 3 |
| All `d`-cones `conv(A U {p})` (Theorem 1.5) | Exact `A_d` root proof | `<= rho_3(A)` | **`= rho_{d-1}(A)` (Exact)** | Resolves Open Prob. 3 |

## Archive Contents

- `enclosing_simplices_R4_improved.tex` — Self-contained LaTeX source (standard TeX Live packages only, embedded TikZ vector figures and bibliography).
- `enclosing_simplices_R4_improved.pdf` — Compiled 28-page PDF monograph.
- `README.md` — Summary of theorems, archive contents, and build/verification commands.
- `SHA256SUMS` — SHA-256 checksums for all distributed files.
- `verification/verify_certificates_R4.cpp` — Standalone ISO C++17 zero-floating-point (`int64_t` / `__int128_t`) verifier certifying both integer fourth-power brackets (`H(K) > 1627/200` globally, `H(K) > 1963/200` at `|T^-| = |T|`) and the 5D dyadic branch-and-bound certificate `H_2(K) >= 247/25 = 9.88` (`v_4^{sym} <= 6400/247`, `2,593` terminal boxes, `< 0.15 s`).
- `verification/certificate_output.txt` — Exact output log from `verify_certificates_R4.cpp`.
- `verification/verify_identities_and_benchmarks.py` — Independent Python verification script testing the monomial-concavity tangent theorem, the exact five-section saddle `16 - 10 r_*^2`, the planar five-point pentagon inequality and rational dual cost `c_{1,1}^{(beta)}`, the 30-arc quadratic energy identity `L_0` and two-interval Popoviciu bound, the cyclic 2-star determinant `11`, the tight-frame Cauchy-Binet identity `e_2(B)`, and numerical prism/cone simplex optimization.

## Reproducing the Compilation and Verification

1. **Compile and run the zero-floating-point 128-bit integer certificate:**
   ```bash
   g++ -O3 -std=c++17 -Wall -Wextra -Werror -fsanitize=signed-integer-overflow -fno-sanitize-recover=all \
       verification/verify_certificates_R4.cpp -o verify_certificates_R4
   ./verify_certificates_R4
   ```

2. **Run the independent algebraic and geometric benchmark suite:**
   ```bash
   python3 verification/verify_identities_and_benchmarks.py
   ```

3. **Compile the LaTeX paper from source:**
   ```bash
   pdflatex -interaction=nonstopmode -halt-on-error enclosing_simplices_R4_improved.tex
   pdflatex -interaction=nonstopmode -halt-on-error enclosing_simplices_R4_improved.tex
   ```

4. **Verify archive integrity:**
   ```bash
   sha256sum -c SHA256SUMS
   ```
