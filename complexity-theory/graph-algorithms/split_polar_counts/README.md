# Subexponential Exact Counting of Split and Pseudo-Split Vertex Deletions via Star-Tree Euler Identities, and a Post-ETH Counting Dichotomy for Coloring by Vertex Cover

This archive contains the complete LaTeX manuscript (`split_polar_counts.tex` and compiled `split_polar_counts.pdf`), modular standard-library Python 3 implementation and verification suite, logged verification transcript (`checks.txt`), external source provenance record (`sources.md`), `Makefile`, and `SHA256SUMS`.

## Summary of Main Results

1. **Unconditional Star-Tree & $C_5$-Core Euler-Characteristic Identities (Theorem 1.1):**
   - For every finite graph $H = (V_H, E_H)$, the bipartite transfer graph $\mathcal{G}(H) = (\mathcal{P}(H), \mathcal{Q}(H))$ between split partitions $(C, I)$ of size $|C| = \omega(H)$ and $|C| = \omega(H) - 1$ linked by isolated-clique-vertex transfers $(C, I, x)$ ($x \in C$, $N_H(x) \cap I = \emptyset$) is empty when $H$ is non-split and a **connected star tree** when $H$ is split, giving $\mathbf{1}[H \text{ is split}] = |\mathcal{P}(H)| - |\mathcal{Q}(H)|$ with zero inclusion-exclusion blowup.
   - Extending to $\{2K_2, C_4\}$-free (pseudo-split) graphs, every graph contains at most one Maffray–Preissmann $C_5$-core $R \in \mathcal{C}_5(H)$ ($V_H \setminus R = C_R \sqcup I_R$, $C_R$ clique universal to $R$, $I_R$ independent isolated from $R$, arbitrary edges between $C_R$ and $I_R$), yielding an exact three-term Euler identity for $\{2K_2, C_4\}$-freeness.

2. **Deterministic Subexponential Exact Weighted Counting in Polynomial Space (Theorem 1.2):**
   - Decomposes the budget-$k$ signed-vertex-weighted generating polynomials $Z_{\mathrm{split}}(G; z)$ and $Z_{\mathrm{psplit}}(G; z)$ into $Z_{\mathcal{P}} - Z_{\mathcal{Q}}$ and $Z_{\mathcal{P}} - Z_{\mathcal{Q}} + Z_{\mathcal{C}_5}$.
   - Factors $Z_{\mathcal{Q}}$ and $Z_{\mathcal{C}_5}$ into $O(n)$ and $O(n^5)$ polynomial convolutions of disjoint `#k-Vertex Cover` pairs, and solves $Z_{\mathcal{P}}$ via greedy $\{2K_2, C_4, C_5\}$ modulator packing ($|M_0| \le 5k$), an exact $(|C_0|+1)(|I_0|+1)$ Cross-Side Move partition, and Modulator-Eligibility disjoint branching ($R = k_{\mathrm{rem}} + \mu \le 11k$).
   - Balancing $\Delta = \lceil (\log k)^{1/4} (\log\log k)^{1/2} \rceil$ yields deterministic time
     $$2^{O\bigl(k (\log\log k)^{1/2} / (\log k)^{1/4}\bigr)} \cdot \operatorname{poly}(|I|)$$
     and **polynomial space** via Route A (`thm:tensor-contraction` over $\mathbb{Z}/2^W\mathbb{Z}$ with $d_{\max} \le 3$), and the same deterministic time bound for unweighted counting via Route B (Anthropic's Lean 4 machine-checked `MainResults.MainTheorem` on linear-size binary-adder-tree 3-CNFs).

3. **Exact Lexicographic Ranking, Unranking, and Uniform Sampling (Theorem 1.3):**
   - Zero-gadget weight pinning ($a_v(1) = 0$ for kept prefix vertices, vertex deletion for deleted prefix vertices) achieves deterministic ranking, unranking, and exact uniform generation in $2^{O(k(\log\log k)^{1/2}/(\log k)^{1/4})} \cdot \operatorname{poly}(n + m)$ time and polynomial space.

4. **Post-ETH Decision-vs.-Counting Dichotomy for `#q-Coloring` Parameterized by Vertex Cover $k$ (Theorem 1.4):**
   - **Hardness (`Theorem 1.4(a)`):** For every fixed $q \ge 3$, even when $G[X]$ has only $O_q(k)$ edges and without color lists, an effectively subexponential $2^{o(k)} \operatorname{poly}(n)$ algorithm for exact unweighted `#q-Coloring` supplied with a size-$k$ vertex cover $X$ solves unrestricted-width `#CNF-SAT` (and `#MAX-CNF-SAT` weight histograms) on $K$ variables and $m$ clauses in $2^{o(K)} \operatorname{poly}(K + m)$ time via a twin-Vandermonde reduction, implying $\mathsf{FPT} = \mathsf{W}[1]$ and $\mathsf{FPT} = \#\mathsf{W}[1]$.
   - **Matching Twin-Quotient Algorithm (`Theorem 1.4(b)`):** Collapsing outside vertices sharing $(N_G(w), L(w))$ into $p$ profiles with effective incidence count $M_{\mathrm{eff}} = |E(G[X])| + \sum_{\tau=1}^p |A_\tau|$ yields deterministic $2^{O_q((k + M_{\mathrm{eff}})/\sqrt{\log(k + M_{\mathrm{eff}} + 4)})} \operatorname{poly}(n)$ exact `#List q-Coloring` in polynomial space.

## Archive Manifest

- `split_polar_counts.tex` — Complete self-contained LaTeX source manuscript.
- `split_polar_counts.pdf` — Compiled 19-page PDF manuscript.
- `identities.py` — Star-tree & $C_5$-core verifiers, Hammer–Simeone split recognizer, certifying $\{2K_2, C_4, C_5\}$ finder, greedy modulator packer, and brute-force deletion polynomials.
- `polar_branching.py` — Disjoint degree-$\Delta$ `#k-Vertex Cover` branching and Cross-Side Move + Modulator-Eligibility $Z_{\mathcal{P}}$ branching.
- `solvers.py` — Closed degree-$\le 3$ Boolean tensor network compiler & exact table-level factor-elimination contractor (Route A), 3-CNF binary-adder-tree compiler & DPLL `#SAT` counter (Route B), rank/unrank/uniform sampler, and Theorem 1.4 twin-Vandermonde `#q-Coloring` reduction.
- `verify.py` — Exhaustive deterministic verification suite (standard library Python 3 only).
- `checks.txt` — Logged verification output from `python3 -B verify.py`.
- `sources.md` — Pinned external theorem provenance and formalization scope boundaries.
- `Makefile` — Build and verification automation (`make check`, `make pdf`).
- `SHA256SUMS` — SHA-256 checksums of all archive files.

## Quick Verification

```bash
python3 -B verify.py
sha256sum -c SHA256SUMS
```
