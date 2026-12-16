# Exact counting of vertex covers and bounded-degree deletion sets

[Topic](../README.md) · [Paper](bounded_degree_counts.pdf) · [LaTeX source](bounded_degree_counts.tex) · [Overview](../../../complexity-overview.pdf)

Lemma 4.1 bounds active incidences by $(r+2)k'(\Delta+r)$. Theorems 1.1–1.4 use that linear bound for signed weights or an alternative unweighted algorithm. For the sharper sparse-assignment estimate in Theorem 8.1 use the [signed score theorem](../../sat/layer_count/README.md). It yields polynomial space and $2^{O_r(k(\log\log k)^2/\sqrt{\log k})}$ time up to polynomial factors, including endpoint weights on vertex covers.

For the [split deletion application](../split_polar_counts/README.md) the vertex-cover routine counts assignments with unit allowed-edge factors. See [long weights](../feedback_sets/README.md) for the precision argument and [finite checks](../../../research_checks.py) for the active-incidence inequality.

## Archive Contents

| File | Description |
| :--- | :--- |
| `bounded_degree_counts.tex` | Full LaTeX manuscript (self-contained proofs, TikZ pipeline figure, worked example). |
| `bounded_degree_counts.pdf` | Compiled PDF manuscript. |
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
