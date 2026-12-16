# Exact split deletion counts and coloring by vertex cover

[Topic](../README.md) · [Paper](split_polar_counts.pdf) · [LaTeX source](split_polar_counts.tex) · [Overview](../../../complexity-overview.pdf)

Section 3 uses a star identity to count each deletion once, even when it has many valid partitions. The [shared vertex-cover algorithm](../bounded_degree_counts/README.md) is used with unit weights on allowed edges. Section 5 budgets precision for descriptions before cancellation.

Theorem 7.1 counts signed deletions by sparse Hamming layers. For a cover of size $k$ with $p$ outside profiles (joint neighborhood and list), Theorem 7.2 uses the exact set of colors in each profile, weighted by onto maps. See the [signed score theorem](../../sat/layer_count/README.md) and the [finite profile checks](../../../research_checks.py).

## Archive Manifest

- `split_polar_counts.tex` — Complete self-contained LaTeX source manuscript.
- `split_polar_counts.pdf` — Compiled PDF manuscript.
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
