# The Post-2026 Complexity of Foundation-Model Attention, Statistical Learning, and Conic Convex Optimization

[Topic](../README.md) · [Study 361 in the overview](../../../complexity-overview.pdf#page=178) · [PDF](attention_learning_optimization_complexity.pdf) · [TeX](attention_learning_optimization_complexity.tex) · [Verifier](verify_attention_learning_optimization_complexity.py)

**Subtitle:** *Exact Curved-Simplex Laws for Causal State-Space Attention, Sub-Hinted Sparse KV-Caches, Leave-One-Out Ridge and Gaussian-Process Inference, and Linear, Semidefinite, and Sum-of-Squares Programming*

## Archive Contents

- `attention_learning_optimization_complexity.tex` — Complete self-contained LaTeX monograph (23 pages, compiles cleanly with `pdflatex` with zero overfull boxes and zero undefined references).
- `attention_learning_optimization_complexity.pdf` — Compiled publication-ready PDF monograph including Tables 1–4 and the Figure 1 TikZ phase diagram.
- `verify_attention_learning_optimization_complexity.py` — Executable 6-module Python, NumPy and SymPy suite checking examples of each algebraic recurrence, affine integer lift, rational LOOCV identity, dual-mode conic SOS step, 2D closed-form phase diagram, and symbolic $C^3$ trilinear mixed derivative with zero mismatches.
- `README.md` — Summary of theorems, provenance discipline, and reproduction instructions.

## Summary of Main Breakthrough Results

1. **Universal 2D Curved-Simplex Law for Gated Causal and Mamba-2 State-Space Dual Attention (Theorem 1.3 & Lemma 2.1):**
   - Over any field $F$ (and division-free over any commutative ring $R$), intra-/inter-chunk decay factorization computes both the exact forward output $Y = \mathrm{SSD}(\Phi_Q, \Phi_K, V, \alpha)$ (allowing arbitrary retention/decay gates $\alpha_t \in R$, including $\alpha_t = 0$ packed-document resets, as well as row-normalized Causal Kernel Attention) and all exact analytical backward gradients $(\mathrm{d}\Phi_Q, \mathrm{d}\Phi_K, \mathrm{d}V, \mathrm{d}\alpha)$ at unique optimal chunk scale $\chi^*(\tau, \delta_v) = m_0 := \min(\tau, \delta_v)$ in time $O_{F,\varepsilon}(n^{E_{\mathrm{Causal}}^*(\tau, \delta_v) + \varepsilon})$, where $M := \max(\tau, \delta_v)$ and
     $$E_{\mathrm{Causal}}^*(\tau, \delta_v) = 1 + M + \frac{m_0^2}{4M} \quad (M > 0), \qquad E_{\mathrm{Causal}}^*(0, 0) = 1.$$
   - Along $\tau = \delta_v$ ($D = d_v = n^\tau$), $E_{\mathrm{Causal}}^*(\tau, \tau) = 1 + \frac{5}{4}\tau$ extends subquadratic causal training and inference from $\tau < 0.50$ ($\Theta(n^{1+2\tau})$ Mamba-2 / GLA) up to $\tau < 0.80$, achieving $O_\varepsilon(n^{13/8+\varepsilon}) = O_\varepsilon(n^{1.625+\varepsilon})$ vs. $\Theta(n^2)$ at $D = d_v = \sqrt{n}$, complemented by an unconditional smooth $C^2$ real lower bound of $n^{\Omega(1,\tau,\delta_v)-o(1)}$.

2. **Dense Softmax Scaling, Sub-Hinted Quantized Sparse/KV-Cache Attention via `AF-F16`, and Unconditional $C^3$ Single-Scalar Softmax Lower Bounds (Theorem 1.4):**
   - Exact forward and backward bidirectional and causal Softmax attention run in $O_\varepsilon(n^{\Omega(1,1,\max(\delta,\delta_v))+\varepsilon})$ time ($O_\varepsilon(n^{2+\varepsilon})$ for all $d, d_v \le \sqrt{n}$).
   - For signed fixed-point quantized queries and keys $Q, K \in \{-B,\dots,B\}^{n\times D}$ ($D = \lfloor n^\tau\rfloor$, $0 < \tau < \varepsilon^* = \frac{\ln 4}{5\ln 10} \approx 0.120412$, $B \le n^{O(1)}$), affine non-negative shift lifting $\widehat{Q} = Q + B\mathbf{1}, \widehat{K} = K + B\mathbf{1}$ coupled with `anthropics/formal-math/3sum-apsp` Corollary 31 (`AF-F16`) preprocesses in subquadratic $O(n^{2-\gamma\tau}\log^2 n)$ time, answers online KV-cache logits in $O(n^{q\tau}\log n) \ll O(D)$ worst-case time, and evaluates sparse-mask Softmax $\mathrm{Attn}_{\mathcal{M}}(Q,K,V)$ in $O(n^{2-\gamma\tau}\log^2 n + |\mathcal{M}|(n^{q\tau}\log n + d_v))$ time.
   - Without SETH or Orthogonal Vectors hypotheses, $C^3$ reverse-mode trilinear extraction proves that even the single scalar residual loss $\frac{1}{2}\|Q + \mathrm{CausalAttn}(Q, K, V)\|_F^2 \in \mathbb{R}$ requires $n^{(1+\delta/2)^2 - o(1)}$ smooth $C^3$ gates counting query preprocessing (superquadratic for $\delta > 2\sqrt{2} - 2 \approx 0.828427$).

3. **Zero-Gap Subquadratic Multi-Task Ridge Regression, Leverage Scores, $n$-Fold LOOCV, and Scalar Gaussian-Process Log-Evidence (Theorem 1.5):**
   - Computes GP log-marginal evidence $\log\det(I_n + \lambda^{-1} X X^{\mathsf{T}})$, all $n$ statistical leverage scores $H_{i,i}(\lambda)$, multi-task Ridge weights $\widehat{W}_\lambda$, and the exact $n\times k$ LOOCV residual matrix $E^{\mathrm{LOO}}$ in $O(nd + nk)$ linear space and $O_\varepsilon(n^{\max((1+\theta/2)^2, \Omega(1,\theta,\kappa))+\varepsilon})$ time ($O_\varepsilon(n^{25/16+\varepsilon})$ at $d = \sqrt{n}$, subquadratic for all $\theta < 2\sqrt{2} - 2$), matched to zero polynomial gap by unconditional $C^3$ single-scalar real lower bounds $n^{(1+\theta/2)^2 - o(1)}$ for both $\log\det(I_n + \lambda^{-1} X X^{\mathsf{T}})$ and $\sum_{i=1}^n H_{i,i}(\lambda)$.

4. **The $\alpha = 5 - 2\omega$ Conic Optimization Knife-Edge and Dual-Mode Rectangular Sum-of-Squares IPM (Theorem 1.6 & Lemma 5.1):**
   - Proves convexity of $w \mapsto \Omega(1, \mu, w)$ on $[0, 1]$ and establishes the exact knife-edge $\alpha = \frac{1}{2} = 5 - 2\omega$ at $\omega = \frac{9}{4}$ with strict interior drop $\Phi_0(\gamma) = 1 + \frac{\gamma}{2} + \frac{1}{4\gamma} < \frac{7}{4}$ on $(\frac{1}{2}, 1)$, resolving deterministic LP, randomized LP, and separable ERM in $O_\varepsilon(n^{9/4+\varepsilon}\log(n/\delta))$ time and generic SDP in closed-form five-piece rational time $E_{\mathrm{SDP}}(\mu)$.
   - Combines rowwise Hadamard gradient diagonals with dual-mode $(\widetilde{H}, \widetilde{H}^{-1})$ rectangular maintenance to solve constrained SOS and Weighted SOS ($L = U^\kappa$, $m = U^\mu$ constraints) in exponent
     $$E_{\mathrm{SOS}}^*(\kappa, \mu) = \max\!\left(\frac{\kappa}{2} + \left(1 + \frac{\kappa}{2}\right)^2,\;\; \frac{\kappa}{2} + \Omega(1, \mu, \kappa),\;\; \kappa - \frac{1}{2} + \Omega\bigl(1, 1, \max(\kappa, \mu)\bigr)\right),$$
     strictly beating both Jiang–Natura–Weinstein (Algorithmica 2023) and SDP reformulations at the five tabulated points (e.g., $\widetilde{O}_\varepsilon(U^{7/3+\varepsilon}) \approx \widetilde{O}(U^{2.3333})$ vs. $\widetilde{O}(U^{2.50})$ and $\widetilde{O}(U^{2.625})$ at $\kappa = \mu = \frac{3}{4}$).

## Reproduction Commands

```bash
# Run the complete 6-module exact algebraic, rational, numerical, and SymPy verification suite
python3 verify_attention_learning_optimization_complexity.py

# Compile the LaTeX monograph to PDF (two passes resolve cross-references and TOC)
pdflatex -interaction=nonstopmode -halt-on-error attention_learning_optimization_complexity.tex
pdflatex -interaction=nonstopmode -halt-on-error attention_learning_optimization_complexity.tex
```

The SDP exponent has a floor of $11/4$ for $0<\mu\le 1/4$. The SOS comparison depends on both parameters. At $\kappa=1$ the JNW bound ties, and at $\kappa=\mu=3/5$ the lifted SDP wins. The verification script checks these cases, the three AF-F16 operating points with conservative rounding, and all five SDP branches. See the [shared corrections record](../../../README.md#corrections-for-studies-361363).
