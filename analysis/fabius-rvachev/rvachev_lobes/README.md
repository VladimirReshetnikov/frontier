# Lobes of the Fourier transform of the Rvachev up-function

Research manuscript, 14 December 2026. Continuation of
`Rvachev_Up_Fourier_Decay-2` in the ProveIt repository
(`Analysis/FabiusFunction/docs/semi-formalized-research-frontiers/drafts/rvachev_up_fourier_decay`).

`Phi(x) = prod_{h>=0} sinc(pi x / 2^h)` is the Fourier transform of up. It has one lobe
on each cell `[m, m+1]`, with height `M_m`. The paper studies these lobes.

## Contents

| file | what it is |
|---|---|
| `lobes_up_fourier.pdf` | the paper (30 pages) |
| `lobes_up_fourier.tex` | its source, one self-contained file (figures are pgfplots) |
| `certify.py`, `certify.txt` | ball-arithmetic certificates T1-T6 and their transcript |
| `shells.c`, `shells.txt` | statistics of all 4.2 million lobes below 2^22 |
| `peaks.py`, `peaks.txt` | finite-level formulas: rho_q, mean lobe profiles, R_{q,K}, gamma_{0,K}, log A_0 |
| `unnormalized.py`, `unnormalized.txt` | peak-to-area ratios computed without any gauge |
| `envelope.py`, `envelope.txt` | terminal profile G, monotone bounds, first-order coefficient, champion lobes |
| `checks.py`, `checks.txt` | both sides of the exact identities at random arguments |

## Main results

Notation: `E_k(x) = x^(-k) exp(-(log x)^2 / (2 log 2))`, `N_k = |Phi| / E_k`,
`L_q f(x) = (1/2) sum_{2z = x mod 1} |sin(pi z)|^q f(z)` with leading eigendata `rho_q, h_q`.

1. **Lattice sampling (Theorem 3.1).** For every q > 0, offset t and shell,
   `2^-(n-1) sum_m N(m+t)^q = c^(qn) sin^q(pi t) (L_q^(n-1) F^q)(t)` exactly.
   Mean lobe profile `p_q(t) = sin^q(pi t) h_q(t) / (rho_q int h_q)`; `p_2 = 2 sin^2(pi t)`.
2. **Peak moments (Theorems 4.1, 4.8).** For q >= 1,
   `sum_m M_m^q / int |Phi|^q -> R_q` over dyadic shells, with and without the gauge.
   `R_1 = 1.9237475251...` (the aggregate peak-to-area constant that the ProveIt synthesis
   lists as numerical evidence only), `2.48851089453 < R_2 < 2.48863018907` (certified).
3. **Typical lobes (Theorems 5.2, 5.4, 5.5).** Central limit theorem for lobe heights,
   areas and lattice samples with variance pi^2/4; geometric-mean constant
   `gamma_0 = 1.786284...`; convergence of the normalized lobe to a random lobe indexed by a
   2-adic integer.
4. **Deep lobes (Theorem 6.1).** The stretched-exponential lower-tail law of the companion
   valley papers holds for lobes with the same constant.
5. **Envelope constants (Theorems 7.6-7.8, Corollary 7.9, Proposition 7.10).** With
   `N = N_k`, `k = 3/2 + log2(pi / sqrt 3)`:
   - `limsup N(x) = N(2/3) C_* = 0.145344267948382061400849...`
   - `sup_{x>=1} N(x) = N(x*) = 0.146084116257349352144352...`, attained only at
     `x* = 2.587941247644345737604327...`
   - the record lobes are those at `floor(2^(n+1)/3) = 1, 2, 5, 10, 21, 42, ...`
   - `sup over shell n = c_inf exp(beta (-1/2)^n + O(4^-n))`, `beta = 0.0163671480...`

## Status of the claims

- **Proved in the paper**, from two imported facts (a spectral gap for `L_q` and a central
  limit theorem, both from the starting manuscript): items 1-3 and Theorem 6.1(a),(b).
  Theorem 6.1(c) also uses the pointwise tail laws of the two companion valley manuscripts.
- **Computer-assisted**: Theorems 7.7 and 7.8 and the enclosure of `R_2`. The finite
  inequalities are checked by `certify.py` in Arb ball arithmetic; the reductions to them
  are proved in the paper.
- **Numerical**: the decimals of `p_1`, `R_1`, `R_3`, `R_4`, `gamma_0`, `beta`; the variance
  offset -13.755 and the unweighted mean 2.10286 of `M_m / area` (these two are not
  theorems).
- The constant `C_* = 1.0446668818...` and the limit theorem behind it first appear in the
  manuscript *Fourier peaks of the Rvachev up-function* (supplied 14 December 2026). The
  present paper gives an independent proof, identifies the weighted supremum as `N(2/3)`,
  and adds the global constant, the extremal lobes and the rate.
- Nothing here has been refereed or formalized in a proof assistant. Novelty is claimed
  relative to the sources in the reference list only.

## Building the paper

    pdflatex lobes_up_fourier.tex     (three times)

TeX Live 2023 or later with `mathpazo`, `lm`, `pgfplots`, `tikz`, `microtype`, `booktabs`,
`titlesec`, `fancyhdr`, `hyperref`.

## Reproducing the computations

    pip install python-flint mpmath numpy
    python certify.py            > certify.txt        # about 10 s
    python peaks.py              > peaks.txt          # about 1 min
    python envelope.py           > envelope.txt       # about 10 s
    python unnormalized.py       > unnormalized.txt   # about 15 s
    python checks.py             > checks.txt         # about 10 s
    gcc -O3 -march=native -fopenmp -o shells shells.c -lm
    ./shells 0 21                > shells.txt         # about 1.5 min on two cores

`certify.py` stops with an assertion error if any certified inequality fails. Its output
ends with `all checks passed`.
