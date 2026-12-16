# Deterministic Subexponential Exact Counting of Vertex Covers and Bounded-Degree Deletion Sets in Polynomial Space

This archive contains the complete LaTeX manuscript, compiled PDF, and finite Python 3 verification suite for exact weighted counting of `#k-Bounded-Degree-r Deletion` and `#k-Vertex Cover` in deterministic subexponential time and polynomial space.

## Main Results

- **Theorem 1.1 (`#k-Bounded-Degree-r Deletion`, fixed $r \ge 0$, non-uniform caps $r_v \in \{0,\dots,r\}$, signed $B$-bit vertex weights):** Deterministic exact count vector $(F_0, \dots, F_k)$ in time $2^{O_r(k (\log\log k)^{2/3} / (\log k)^{1/6})} \cdot \mathrm{poly}(|I|)$ and polynomial space (Route A, conditional on OpenAI's scalar Boolean tensor contraction theorem).
- **Theorem 1.2 (Edge-Weighted `#k-Vertex Cover`, $r = 0$, signed $B$-bit vertex and edge weights with $b_e(0,0)=0$):** Deterministic exact count vector in sharper time $2^{O(k (\log\log k)^{1/2} / (\log k)^{1/4})} \cdot \mathrm{poly}(|I|)$ and polynomial space.
- **Theorem 1.3 (Route B, Lean-Verified `#k-SAT`):** Unweighted exact counting achieving the same asymptotic time bounds using only Anthropic's Lean 4 machine-checked `#k-SAT` theorem via a linear-size binary-adder-tree 3-CNF encoding.
- **Theorem 1.4 & Corollary 1.5:** Exact lexicographic ranking, unranking, and uniform sampling of size-$k$ solutions; exact counting of Independent Vertex Covers; and exact computation of the bivariate edge-coverage polynomial $\sum_{|S|\le k} x^{|S|} y^{|E(G[S])|}$.

## Archive Contents

| File | Description |
| :--- | :--- |
| `bounded_degree_counts.tex` | Full LaTeX manuscript (self-contained proofs, TikZ pipeline figure, worked example). |
| `bounded_degree_counts.pdf` | Compiled 13-page PDF manuscript. |
| `branching.py` | Exact disjoint truncated-neighborhood branching, Rule 0 forcing, edge-weight absorption, and active/free kernel split. |
| `tensor_model.py` | Route A bounded-degree Boolean tensor network analysis, modular $\mathbb{Z}/2^W\mathbb{Z}$ evaluation, signed lifting, and Newton interpolation. |
| `cnf_encoder.py` | Route B linear-size binary adder tree Tseitin 3-CNF encoder and exact DPLL verifier. |
| `sampling.py` | Exact lexicographic ranking, unranking, and uniform sampling via unary-weight self-reducibility. |
| `verify.py` | Exhaustive finite verification suite (structured graphs, 60 random instances, 15 signed edge-weighted `#k-VC` instances, IVC, bivariate coverage, 15 Route B `#3-SAT` instances, rank/unrank bijection, worked example). |
| `checks.txt` | Recorded output transcript from running `python3 -B verify.py`. |
| `sources.md` | Exact pinned commit URLs, theorem identifiers, and proof-boundary notes for external inputs. |
| `Makefile` | Build and verification targets (`make pdf`, `make verify`, `make clean`). |
| `SHA256SUMS` | SHA-256 checksums for all deliverable files. |
| `README.md` | This overview file. |

## Quick Start

```bash
# Re-run the full finite verification suite (uses only Python 3 standard library)
python3 -B verify.py

# Recompile the PDF manuscript
pdflatex bounded_degree_counts.tex && pdflatex bounded_degree_counts.tex
```

## Proof-Boundary Note

All combinatorial, algebraic, and circuit-encoding steps (disjoint branching, edge-weight absorption, active-kernel bounds, free-vertex factoring, bounded-degree tensor compilation, modular lifting/interpolation, 3-CNF adder-tree encoding, and self-reducible ranking/sampling) are proved self-containedly in the manuscript. Only the final leaf-evaluation primitive is imported (`thm:tensor-contraction` for Route A; `MainResults.MainTheorem` for Route B). The Python suite verifies the finite reductions exhaustively using reference evaluators rather than implementing the asymptotic external contraction routines.
