# Infinite Divisorial Intersections, Higher-Rank Syzygy Lattices, and Bounded-Rank Unipotent Factorizations over the Omnific Integers

This archive contains the complete LaTeX source, compiled PDF monograph, and reproducible Python/SymPy verification suite resolving three open problems from the [`VladimirReshetnikov/frontier/surreal-numbers/omnific-integers`](https://github.com/VladimirReshetnikov/frontier/tree/main/surreal-numbers) research collection (Papers III and V, December 2026):

1. **Theorem A & Theorem B (Set-Indexed Principal Intersections — Paper III, Question 1):**
   - Proves that every nonempty set-indexed intersection $\bigcap_{\alpha \in S} a_\alpha R$ of principal fractional ideals over $R \in \{\mathbf{Oz}, \mathbf{Oz}[i], \mathbf{Oz}[\zeta_3], \mathbb{R}+\Pi_{\mathbb{R}}, \mathbb{C}+\Pi_{\mathbb{C}}\}$ is a nonzero fractional ideal (whereas proper-class intersections can vanish), and that every set-indexed *monomial* intersection $\bigcap_{\alpha \in S} c_\alpha t^{g_\alpha} R$ collapses back to the four finite-intersection types ($R$, $I_0$, $I_H$ at set-cofinal cuts, and $M_H$ at active cuts).
   - Constructs, at every Archimedean scale $s \in \mathcal{S}$ and for every infinite, co-infinite subset $E \subset \mathbb{N}_{\ge 1}$, the countable intersection $L_{s,E} = \bigcap_{m=1}^\infty \prod_{k \in E, k \le m} (\Omega_s^{1/2^k}+1)R = \bigcup_{r=1}^\infty y_{E,r}(\Omega_s)R$. Proves that $L_{s,E}$ is nonprincipal, countably generated, flat, divisorial ($L_{s,E}^v = L_{s,E}$), of exact projective dimension $\operatorname{pd}_R(L_{s,E}) = 1$, with multiplier ring $\operatorname{mult}(L_{s,E}) = R$, and $L_{s,E} \cong_R L_{s',E'} \iff (s = s' \text{ and } |E \triangle E'| < \infty)$.

2. **Theorem C (Higher-Rank Subspace Lattices $\Lambda(V) = V \cap R^n$ — Paper III, Question 3):**
   - Proves complete splitting into scalar Theorem-A modules whenever $d \in \{1,n\}$, whenever $V = V_0 \otimes_k K$ is defined over $k$, whenever $V$ is any monomial hyperplane, and whenever $V \subset K^3$ is defined by one outer germ and two monomials.
   - Proves that for every intermediate dimension $2 \le d \le n-1$ ($n \ge 3$) and every real-layer cut $H_s = H^-_{e_s}$, the Koszul syzygy hyperplane lattices $\Lambda(V_{H_s,d+1})$ (and nondegenerate $\mathrm{SL}_n(\mathbb{Z})$-embedded $d$-planes in $K^n$, as well as mixed two-germ plus one-monomial planes in $K^3$) are strictly indecomposable over $R$ (zero nontrivial idempotents in $\operatorname{End}_R(\Lambda(V))$), require $\binom{d+1}{2}$ generators over $M_{H_s}$, have $\operatorname{pd}_{M_{H_s}}(\Lambda(V)) = d-1$, and exhibit the Plücker exterior defect $\mathfrak{a}_{d+1}^{d-1} M_{H_s}\mathbf{u} \subsetneq M_{H_s}\mathbf{u}$.

3. **Theorem D (Bounded-Rank Unipotent Loop Capacity $M_d^{(k)}(m,q)$ — Paper V, Question 5):**
   - Determines the exact attainable differential two-form rank spectrum $0, 2, \dots, M_d^{(k)}(m,q)$ (and $0, 2, \dots, 2M_d^{(k)}(m,q)$ for unrestricted polynomial loops in $\mathrm{SL}_d(L[T])$) for products of $m$ commutators and $q$ unipotents satisfying $\operatorname{rank}(C_\nu - I_d) \le k$ ($1 \le k \le d-1$), unifying shears ($k=1$) and arbitrary unipotents ($k=d-1$) via a strict pairwise block-merging inequality and explicit rational closing tuples in $\mathrm{SL}_{j_k}(\mathbb{Q})$ ($j_k = \min(d, \lfloor qk/2 \rfloor)$).

## Archive Contents

- `omnific_divisors_syzygies.tex` — Self-contained LaTeX manuscript.
- `omnific_divisors_syzygies.pdf` — Compiled PDF monograph (compiled with `pdflatex`).
- `verify_omnific_results.py` — Reproducible exact symbolic and rational-algebraic verification suite (Python 3.10+ and SymPy).
- `verification_output.txt` — Captured output log from running `verify_omnific_results.py`.
- `README.md` — Package overview and build instructions.

## Reproducing the Build and Verification

```bash
pdflatex -interaction=nonstopmode -halt-on-error omnific_divisors_syzygies.tex
pdflatex -interaction=nonstopmode -halt-on-error omnific_divisors_syzygies.tex
python3 verify_omnific_results.py
```
