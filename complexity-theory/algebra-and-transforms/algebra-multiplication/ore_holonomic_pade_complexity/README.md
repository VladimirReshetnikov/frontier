# The Post-2026 Asymptotic Complexity of Ore Operator Algebras, Holonomic Recurrences, p-Curvature, and Rectangular Hermite-Padé Approximants

[Topic](../README.md) · [Study 362 in the overview](../../../complexity-overview.pdf#page=179) · [PDF](ore_holonomic_pade_complexity.pdf) · [TeX](ore_holonomic_pade_complexity.tex) · [Verifier](verify_ore_holonomic_pade_complexity.py)

## Archive Contents

- `ore_holonomic_pade_complexity.tex` — Complete LaTeX monograph source (compiles cleanly with both `pdflatex` and `lualatex` using standard TeX Live packages).
- `ore_holonomic_pade_complexity.pdf` — Compiled 34-page research monograph PDF.
- `verify_ore_holonomic_pade_complexity.py` — Seven-module exact symbolic, finite-field, and finite-ring verification suite (Python 3 + `sympy` + `fractions`).
- `README.md` — Build and verification instructions and summary of main theorems.

## Building the PDF

```bash
pdflatex -interaction=nonstopmode -halt-on-error ore_holonomic_pade_complexity.tex
pdflatex -interaction=nonstopmode -halt-on-error ore_holonomic_pade_complexity.tex
```

(Also compatible with `lualatex`.)

## Running the Exact Verification Suite

```bash
python3 verify_ore_holonomic_pade_complexity.py
```

All seven verification modules run deterministically with exact integer, rational, prime-field, composite-ring (`Z/24Z`), and symbolic `SymPy` arithmetic (zero floating-point tolerances).

## Summary of Main Breakthrough Results

1. **Theorem 1.1 (Three-Way Symmetric Complexity Law for Anisotropic Weyl and Shift Ore Algebras):**
   Establishes the zero-gap complexity law
   $$\Theta^*\!\left(D R \cdot \min(D, R, p_{\mathrm{eff}}(F))^{1/4} + D R \sqrt{\log(2 + D R)}\right)$$
   for bidegree-$(D, R)$ multiplication in both the Weyl algebra $A_1(F)$ and the Shift Ore algebra $S_1(F)$ over any field $F$ of characteristic $p \ge 0$, together with matching single-shot nonscalar rational circuit ($L_{\mathrm{ns},F} \ge \Omega(D R \, r_*^{1/4})$) and division-free circuit lower bounds. Introduces an explicit *Truncated Frobenius-Azumaya Splitting* $\Psi_{M,N} : A_1(F)_{<pM,<pN} \xrightarrow{\sim} \operatorname{Mat}_p(F[X,Y]/(X^M,Y^N))$ inverted in quasilinear $O_\varepsilon(D R \log p (\log(DR))^{1/2+\varepsilon})$ operations via cyclic-diagonal Toeplitz convolutions, a zero-extension prime-subfield central quotient $A_1(F)[X]/(\tilde{x}^p - X)$, and a division-free integer Stirling anti-embedding $\mathcal{L}_{\mathrm{op}} : S_1(\mathcal{R}) \hookrightarrow A_1(\mathcal{R})^{\mathrm{op}}$ valid over every commutative ring.

2. **Theorem 1.2 (Uniform Artin-Schreier Central Decomposition & Dual Azumaya-Factorial $p$-Curvature):**
   Resolves the 2014 open problem of Bostan, Caruso, and Schost on `decompose_central` ($f(\theta) = \psi(\theta^p - \theta) \mapsto \psi(Z)$ for $e = \lfloor d/p\rfloor + 1 > p$), proving both an exact Tate-residue binomial formula depending solely on $f(\theta) \bmod \theta^e$ and a self-similar Frobenius-Pascal 1D-convolution recursion running in uniform $p$-independent time $O_\varepsilon((1 + \frac{\log e}{\log p}) e (\log(2+e))^{1/2+\varepsilon})$. Proves the truncated Azumaya reduced-norm identity $\Xi_{x,\partial}(L)(X,Y) = \det(\Psi_{d+1,r+1}(L))$ in $K[X,Y]/(X^{d+1},Y^{r+1})$, breaking the $n^{13/4+\theta/2}$ $p$-curvature barrier at $d=r=n, p=n^\theta$ across all $0 \le \theta < 5/7$ and attaining the $\widetilde{O}_p(d r)$ output-size optimum for fixed $p$.

3. **Theorem 1.3 (Tilted Rectangular Baby-Step / Giant-Step for Holonomic Matrix Factorials):**
   Evaluates $U_N = A(N-1)\cdots A(0) U_0$ ($A \in \operatorname{Mat}_r(F[X]_{\le d})$, $U_0 \in F^{r \times s}$, $s = \lfloor r^\sigma\rfloor$) at the tilted horizon $B^*(\sigma) = \lceil \sqrt{N/d}\, r^{(\omega_F(1,1,\sigma)-9/4)/2}\rceil$, achieving the $C^1$-smooth exponent $E_{\mathrm{hol}}(\sigma) = \frac{9/4 + \omega_F(1,1,\sigma)}{2}$ ($17/8 = 2.125$ for $0 \le \sigma \le 1/2$, $\frac{13}{8} + \frac{\sigma}{2} + \frac{1}{8\sigma}$ for $1/2 \le \sigma \le 1$), shaving $r^{1/8}$ off Bostan-Gaudry-Schost while batching up to $\lfloor\sqrt{r}\rfloor$ trajectories for free, alongside $O_\varepsilon(\sqrt{N}(\log N)^{1/2+\varepsilon})$ operations for $N! \bmod P$ and $O_\varepsilon(N(\log N)^{5/2+\varepsilon})$ bit complexity for $N$-digit binary-splitting holonomic constants.

4. **Theorem 1.4 (Exact Two-Phase Hermite-Padé Order-Basis Law & Stride-$2D$ Scalar Lower Bound):**
   Constructs a Stride-$2D$ nilpotent-spillover family showing that even *scalar* ($m = 1$) simultaneous Hermite-Padé shift-Popov approximation linearly outputs all $2D - 1$ coefficients of untruncated $\Theta(n) \times \Theta(n)$ polynomial matrix multiplication of degree $\Theta(\sigma / n)$ over every field (including $\mathbb{F}_2$), proving $\Omega(m n^{5/4} \sigma)$ nonscalar lower bounds for $m\sigma \ge 12n$ and pinning down the complete zero-gap two-phase exponent surface $E_{\mathrm{HP}}^*(\mu, s) = (1 + \rho/2)^2$ ($\rho = \mu + s \le 1$) and $5/4 + \rho$ ($\rho \ge 1$) with first-order slope jump $3/2 \to 1$ at $m\sigma = n$.

5. **Theorem 1.5 (Multivariate PDE Weyl Algebras $A_\ell(F)$, Parallel Depth, and $\sqrt{3M}$ Cache-Oblivious I/O Collapse):**
   Establishes the multiplicative coordinate-wise minimum law $\Theta^*(V_{\mathrm{in}} R_{\mathrm{eff}}^{1/4} + V_{\mathrm{in}}\sqrt{\log(2+V_{\mathrm{in}})})$ for $A_\ell(F)$ where $R_{\mathrm{eff}} = \prod_{s=1}^\ell \min(D_s, R_s, p_{\mathrm{eff}}(F))$, $O(\log n)$ parallel depth for isotropic $(n,n)$ Ore multiplication in characteristic $0$, $p > 4n+2$, or fixed $p$, and a sharp cache-oblivious I/O collapse from $\Theta^*(\frac{V_{\mathrm{in}} R_{\mathrm{eff}}^{1/4}}{B M^{1/8}} + \frac{V_{\mathrm{in}}}{B} + 1)$ down to $\widetilde{\Theta}(\frac{V_{\mathrm{in}}}{B} + 1)$ whenever $R_{\mathrm{eff}} \le \sqrt{3M}$.

### Rectangular order-basis checks

[Module 6](verify_ore_holonomic_pade_complexity.py) calls [the multirow checks](check_362_folding.py). In Lemma 5.1 the next slot on the same row is $c+m$. With $q=mq_0$ carriers the readout has $q-m$ columns. For $m\le n<6m$ and $n\ge2$, Section 5.2 uses $\min(m,\lfloor n/2\rfloor)$ active rows and transposed input blocks. The checks cover both rectangular branches and odd order padding. See the [shared corrections record](../../../README.md#corrections-for-studies-361363).
