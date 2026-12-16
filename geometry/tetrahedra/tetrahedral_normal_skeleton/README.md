# Normal-Skeleton Localization and Linearized Four-Star Averaging

**Universal Three-Dimensional Tetrahedral Enclosure Bound Below `35/4`**

## Main Result

For a compact convex body $K \subset \mathbb{R}^3$ with nonempty interior, let $m(K)$ denote the minimum volume of a tetrahedron containing $K$, and set $v_* = \sup_K m(K)/|K|$. Synthesizing structural ideas from the four supplied research reports with three new geometric mechanisms, this package proves the strict pointwise inequality

$$m(K) < \frac{5625}{643}\,|K|$$

and narrows the universal interval to

$$\frac{9}{2} \le v_* \le \frac{5625}{643} = 8.748055987558320\ldots < \frac{35}{4} = 8.75.$$

Relative to the four supplied reports:
- `tilted_star_enclosure.zip` (Report T): $270000/30691 = 8.797367306\ldots$ ($r > 3.0691$)
- `tetrahedral_refinement.zip` (Report R): $67500/7673 = 8.797080672\ldots$ ($r > 3.0692$)
- `tetrahedral_centroid_averaging.zip` (Report CA): $60000/6821 = 8.796364169\ldots$ ($r > 3.06945$)
- `tetrahedral_star_contacts.zip` (Report SC): $27000/3071 = 8.791924455\ldots$ ($r > 3.0710$)

the new upper bound $5625/643$ ($r > R_* = 1929/625 = 3.0864$) lowers the upper endpoint by $86625/1974653 \approx 0.043868467$ below Report SC (more than $8.5\times$ Report SC's step beyond Report R), reducing the remaining interval width above $9/2$ by a further $1.022116\%$.

## Archive Contents

- `tetrahedral_normal_skeleton.tex` — Self-contained LaTeX manuscript with complete analytic proofs.
- `tetrahedral_normal_skeleton.pdf` — Compiled 19-page PDF paper (zero LaTeX warnings or overfull boxes).
- `verify.py` — Standard-library Python 3 exact rational arithmetic verifier (`fractions.Fraction` only; zero third-party dependencies, zero floating-point checks).
- `verification.txt` — Recorded exact verification output produced by `python3 verify.py`.
- `make_figures.py` — Reproducible figure generation script for Figure 1.
- `figures/normal_skeleton_crossover.pdf` — Vector PDF figure included in the paper.
- `figures/normal_skeleton_crossover.png` — High-resolution raster preview of Figure 1.
- `figures/figure_values.json` — Exact plotted breakpoint and crossover coordinates.
- `PROOF_AUDIT.md` — Lemma-by-lemma logical dependency map and audit checklist.
- `SOURCES.md` — Bibliographic sources and summary of the four supplied reports.
- `SHA256SUMS.txt` — SHA-256 checksums of all files in the archive.

## Reproducing Verification and Compilation

1. **Run exact rational verification** (requires only Python 3 standard library):
   ```bash
   python3 verify.py
   ```
2. **Regenerate figures** (optional; requires `matplotlib`):
   ```bash
   python3 make_figures.py
   ```
3. **Compile the LaTeX manuscript**:
   ```bash
   pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_normal_skeleton.tex
   pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_normal_skeleton.tex
   ```
4. **Verify checksums**:
   ```bash
   sha256sum -c SHA256SUMS.txt
   ```
