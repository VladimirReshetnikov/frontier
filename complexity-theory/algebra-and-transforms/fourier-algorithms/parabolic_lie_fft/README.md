# Parabolic Intertwining and Sub-N^{omega/2} Group Fourier Transforms on Rank-2 Linear and Twisted Rank-1 Simple Groups of Lie Type

[PDF](parabolic_lie_fft.pdf) · [TeX source](parabolic_lie_fft.tex) · Use the parabolic transform with the exceptional transvection class, torus weights, and central-character twists.

This archive contains the complete research manuscript, compiled PDF, and Python verification suites supporting the analysis of sub-$N^{\omega_0/2}$ complex group Fourier transforms across $\mathrm{PSL}_3(\mathbb{F}_q)$ (and $\mathrm{PGL}_3, \mathrm{SL}_3, \mathrm{GL}_3$), all three twisted rank-1 finite simple families of Lie type ($\mathrm{PSU}_3(\mathbb{F}_q)$, Suzuki $\mathrm{Sz}(q) = {}^2B_2(q)$, and Ree ${}^2G_2(q)$), their projective group algebras $\mathbb{C}^\alpha[G]$, and exact unconditional $O(N \log N)$ (conditional $O_\varepsilon(N(\log N)^{1/2+\varepsilon})$) transforms on congruence matrix groups $\mathrm{SL}_3(\mathbb{Z}/p^a\mathbb{Z})$ and $\mathrm{GL}_3(\mathbb{Z}/p^a\mathbb{Z})$ for $a \ge 2$.

## Contents

- `parabolic_lie_fft.tex`: Standalone LaTeX manuscript (compiles cleanly with standard `pdflatex` or `lualatex`, two passes).
- `parabolic_lie_fft.pdf`: Compiled publication-formatted PDF paper.
- [Exact Bessel class check](verify_bessel.py) compares every coefficient of the character formula against the induced action for $q=2,3,5$, including the transvection at $r=-1$. It uses only the Python 3.8+ standard library.
- `verify_parabolic_fft.py`: Self-contained Python 3 (`numpy` + standard library `fractions`) verification suite checking all finite decompositions, $Q_s$-intertwining identities, matrix-based Bessel--Kloosterman sums (both regular $b \ne 0$ and degenerate $b = 0$ loci), cuspidal Mellin moduli, end-to-end fast transforms on $\mathrm{PGL}_3(\mathbb{F}_3)$ ($|G| = 5{,}616$, $\dim \mathrm{St}_3 = 27$) and $\mathrm{PGU}_3(\mathbb{F}_2)$ ($|G| = 216$, $\dim \mathrm{St} = 8$), Borel Plancherel identities on $\mathrm{Sz}(q)$ and ${}^2G_2(q)$, adjoint non-invariance on $\mathfrak{sl}_3(\mathbb{F}_p)$, and all rational complexity exponents.
- `README.md`: Package documentation and reproduction instructions.

## Reproducing Compilation and Verification

```bash
python3 verify_bessel.py
python3 verify_parabolic_fft.py
pdflatex -interaction=nonstopmode -halt-on-error parabolic_lie_fft.tex
pdflatex -interaction=nonstopmode -halt-on-error parabolic_lie_fft.tex
```
