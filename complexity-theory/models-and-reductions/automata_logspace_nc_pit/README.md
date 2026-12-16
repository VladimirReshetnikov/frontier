# Fixed-Alphabet Two-Way Automaton Succinctness, Probabilistic Coin-Clock Separation, and Deterministic Logspace Spectral and Noncommutative Identity Testing

This archive contains the self-contained LaTeX manuscript, compiled PDF, runnable Python 3 verification suite, and recorded verification report for the paper:

> **Fixed-Alphabet Two-Way Automaton Succinctness, Probabilistic Coin-Clock Separation, and Deterministic Logspace Spectral and Noncommutative Identity Testing**

## Summary of Main Results

1. **Theorem 1.1 (Fixed-Binary-Alphabet Sakoda–Sipser Determinization, $2\mathsf{NFA}$ Complementation, and the $|\Sigma|=2$ Phase Transition)**:
   Resolving the fixed-alphabet and transition-table-size questions left open in `OpenAI 129.1` and `129.2`, we construct a two-pass row-delimited binary $2\mathsf{NFA}$ $M_h^{\mathrm{bin}}$ over $\Sigma = \{0, 1\}$ with $m = 2h^2 + 12h + 2$ states (and a one-way binary $1\mathsf{NFA}$ $N_h^{\mathrm{bin}}$ with $m_1 = 3h^3 + h^2 + 2$ states), paired with a Block-Boundary Automaton Contraction Lemma mapping any $s$-state binary $2\mathsf{DFA}$ (resp. complementing $2\mathsf{NFA}$) to a $(2s + 2)$-state $2\mathsf{DFA}$ (resp. $2\mathsf{NFA}$) over $\mathcal{R}_{[h]}$. Consequently, over $\Sigma = \{0, 1\}$, both $2\mathsf{DFA}$ determinization and $2\mathsf{NFA}$ complementation require $2^{\Omega(\sqrt{m})}$ states ($2^{\Omega(m_1^{1/3})}$ from $1\mathsf{NFA}$, and $2^{\Omega(T_{\mathrm{bits}}^{1/4})}$ in complete transition-table bit-length), establishing an exact alphabet-size phase transition at $|\Sigma| = 2$ against Geffert–Mereghetti–Pighizzini's $O(m^8)$ unary ($|\Sigma| = 1$) upper bound.

2. **Theorem 1.2 (The Probabilistic Two-Way State-Succinctness Landscape)**:
   - **(a)** An Endmarker-Synchronized Coin-Clock $2\mathsf{PFA}$ with $h + 5$ rational-coin states (or $O(h^2 + \log(1/\varepsilon))$ strictly fair-coin $\{0, 1/2, 1\}$ states, including over $\Sigma = \{0, 1\}$) halts with probability $1$ and recognizes $\mathsf{OWL}_h$ with one-sided error $(0, 1 - \varepsilon)$ (and $\overline{\mathsf{OWL}_h}$ with error $(\varepsilon, 1)$), establishing an unconditional exponential state-succinctness separation of $2\mathsf{PFA}$ simultaneously over $2\mathsf{DFA}$ and $2\mathsf{NFA}$ on regular languages.
   - **(b)** Every $r$-sweep bounded-error $2\mathsf{PFA}$ for $\mathsf{OWL}_h$ requires $2^{\Omega(h / r)}$ states ($2^{\Omega(\sqrt{m} / r)}$ over $\{0, 1\}$), already on two-block inputs.
   - **(c)** Via `OpenAI 103` ($\mathsf{L} = \mathsf{RL} = \mathsf{BPL}$), multi-head polynomial-time probabilistic automata collapse effectively ($\bigcup_{k\ge 1} 2\mathsf{PFA}_{\mathrm{poly}}(k) = \bigcup_{k\ge 1} 2\mathsf{DFA}(k) = \mathsf{L}$), and any logspace-uniform $\mathrm{poly}(h)$-state, $(n+h)^{O(1)}$-time single-head $2\mathsf{PFA}$ family for $\mathsf{OWL}_h$ collapses $\mathsf{NL} = \mathsf{L}$.

3. **Theorem 1.3 (True Deterministic $O(\log N)$-Space Undirected and Eulerian Directed Laplacian Solvers and Width-$w$ ROABP Equivalence)**:
   Using `OpenAI 103` (`thm:fixed-precision` and `cor:certified-search`), we eliminate the $\log\log N$ space overhead of Murtagh–Reingold–Sidford–Vadhan (2017) and extend true deterministic $O(\log N)$-space, $\mathrm{poly}(N)$-time inverse-polynomial approximation to both undirected and asymmetric strongly connected Eulerian directed Laplacian systems $L_G x = b$, effective resistances, electrical flows, and discrete Dirichlet problems, while solving equivalence testing and non-vanishing witness search for width-$w$ Read-Once Oblivious ABPs in deterministic $O(w \log N)$ space and $N^{O(w)}$ time.

4. **Theorem 1.4 (Telescoping Factorial-LCM Denominator Law and Logarithmic-Bit Small-Prime Hitting Lists for Noncommutative Formulas and Acyclic ABPs)**:
   Analyzing `OpenAI 116.2`'s rational iterated-integral hitting tuple $\mathbf{T}_{n,s} \in \mathrm{Mat}_d(\mathbb{Q})^n$ ($d = 2ns^2$), we prove that $\Lambda_{n,d} = (d - 1)! \cdot \mathrm{lcm}(1,\dots,n)^{d-1}$ clears every coordinate of $f(\mathbf{T}_{n,s}) e_0 \in \mathbb{Q}^d$ simultaneously. Reducing $\mathbf{T}_{n,s}$ modulo the first $O(n^2 s^2 + n s^2 \log(ns) + s B)$ primes $p > \max(n, d)$ yields a logspace-constructible hitting list of $O(\log(n + s + B))$-bit prime-field matrix tuples of dimension $d = 2ns^2$ (improving `OpenAI 116.1`'s $O(n^3 s^6)$ dimension by $\Theta(n^2 s^4)$ and compressing black-box/streaming vector-action evaluation workspace to $O(n s^2 \log(n + s + B))$ bits).

## Directory Layout

- `automata_logspace_nc_pit.tex` — Self-contained LaTeX manuscript (`pdflatex` and `lualatex` compatible).
- `automata_logspace_nc_pit.pdf` — Compiled PDF manuscript.
- `src/two_way_automata.py` — Binary $2\mathsf{NFA}$/$1\mathsf{NFA}$ builders, Block-Boundary Automaton Contraction compiler, and exact rational Markov solver for the $(h+5)$-state Coin-Clock $2\mathsf{PFA}$.
- `src/logspace_laplacian_roabp.py` — Lazy-walk Green's-operator Laplacian solver for undirected and asymmetric Eulerian digraphs, plus deterministic width-$w$ ROABP equivalence & witness search.
- `src/nc_modular_pit.py` — Exact `Fraction` and small-prime modular hitting tuples $\mathbf{T}_{n,s} \bmod p$, universal denominator $\Lambda_{n,d}$ verifier, and $O(d)$-vector noncommutative formula evaluator (tested on Amitsur–Levitzki $S_4$ and Jacobi identities).
- `tests/run_all_verifications.py` — Master test runner reproducing all finite verifications.
- `results/verification_report.json` — Recorded machine-verified test report.

## Reproducing Verifications and PDF Compilation

```bash
python3 tests/run_all_verifications.py
pdflatex -interaction=nonstopmode -halt-on-error automata_logspace_nc_pit.tex
pdflatex -interaction=nonstopmode -halt-on-error automata_logspace_nc_pit.tex
```
