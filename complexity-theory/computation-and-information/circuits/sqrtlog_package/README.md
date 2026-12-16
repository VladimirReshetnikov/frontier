# Shifting below the routing barrier

Boolean circuits of size n (log n)^(1/2+o(1)) for integer multiplication and
barrel shifting, and a coding–routing gap.

Research note prepared by an AI assistant (Claude) on 14 December 2026.
It has not been peer reviewed.

## Status in one paragraph

Every result here is **conditional**. The note takes as hypotheses three
theorems claimed in the OpenAI preprint *The logarithmic exponent of finite
Fourier transforms* (November 24, 2026). Those proofs were not checked and the
accompanying Lean development was not compiled. Given the hypotheses, the
proofs in `paper.pdf` are complete and short: they are reductions, and the
depth is in the imported theorems. If the imported theorems fail, nothing here
survives.

## What is proved (given the hypotheses)

| # | Statement | Needs |
|---|-----------|-------|
| Theorem 3.3 | n-bit integer multiplication has Boolean circuits (fan-in 2) of size O_ε(n (log n)^(1/2+ε)). Same for squaring, division with remainder, integer square root, modular multiplication (Corollary 3.6). | F↑ **or** C↑ |
| Theorem 4.2 | The cyclic shift (x, k) ↦ x rotated by k has Boolean circuits of the same size; with C↑ it is an XOR/AND circuit of size C_α n (1+log n)^α + 7n. | F↑ / C↑ |
| Theorem 5.1 | Bounded-degree undirected networks with n source–sink pairs where a binary network code has rate 1 and every fractional routing has rate O_ε((log n)^(−1/2+ε)). The Ω(n log n) bound for multiplication circuits that Afshani–Freksen–Kamma–Larsen derived from the network coding conjecture is false (Corollary 5.2). | F↑ **or** C↑ |
| Propositions 4.4, 4.5 | Translations in abelian groups of bounded exponent, affine maps on Z_p and Möbius maps on the projective line (a sharply 3-transitive family on p+1 wires) in N (log N)^(1/2+o(1)) gates. | F↑ / C↑ |
| Proposition 6.1 | A shifter that is correct as a formal bilinear identity needs Ω(n √log n) gates. No lower bound is claimed for general Boolean shifters. | C↓ |

The hypotheses (exact statements are in Section 2.3 of the paper):

| Label | Source statement | What the source repository says about verification |
|-------|------------------|-----------------------------------------------------|
| F↑ | Theorem 1.1, upper bound: Fourier transform of a finite abelian group of order N has linear circuits with C_ε N (1+log N)^(1/2+ε) gates | listed as Lean-formalized (`lean/docs/130.md`) |
| C↑ | Theorem 7.1: formal polynomial multiplication over any field in C_α n (1+log n)^α operations | manuscript proof; not listed in the formalization note |
| C↓ | Corollary 8.2, lower bound c n √log n | manuscript proof; not listed in the formalization note |

Theorem 3.3, Theorem 4.2(a) and Theorem 5.1 are proved from F↑ alone (plus
Linnik's theorem), so they rest on the part of the import that the repository
reports as formalized. The XOR/AND form of the shifter (Theorem 4.2(b)) needs
C↑, and the lower bound of Proposition 6.1 needs C↓.

## How much of this is new

Calibrate accordingly:

- The reductions are standard technique (Kronecker segmentation, Barrett
  reduction, a two-level bootstrap, the shift-to-multiplication reduction and
  the distance-counting argument of Afshani et al.). What the note adds is the
  precise Boolean-circuit statements and complete proofs.
- I searched `openai/math`, `anthropics/formal-math`, the ProveIt
  `docs/theorems` tree and the four catalogue files supplied with the request.
  I found no statement about Boolean circuits for multiplication or shifting,
  and no quantitative coding–routing gap. The tape preprint cites two 2026
  arXiv papers as having refuted the multiple-unicast conjecture; I could not
  read them, nor anything on hexagonmath.org or arXiv (blocked by the network
  policy of this environment). So I cannot rule out that these consequences
  already appear elsewhere.
- An earlier plan included a classification of Kronecker powers of fixed
  matrices. I dropped it after finding that the ProveIt package
  `tensor_transform_classification` already proves it in greater generality.
  Nothing about Kronecker powers is claimed here.

## Files

```
paper.tex, paper.pdf     the note (14 pages)
README.md                this file
SOURCES.md               provenance of every imported statement and of the novelty search
run_all.sh               re-runs all checks (about two minutes)
build_package.sh         rebuilds the PDF, SHA256SUMS and the zip archive
code/circuits.py         small gate-level circuit library (AND/XOR, bit-parallel evaluation, fan-out reduction)
code/intmul.py           integer multiplier of Theorem 3.3, both proof routes, optional two-level bootstrap
code/shifter.py          XOR/AND shifter of Theorem 4.2(b)
code/test_intmul.py, code/test_shifter.py, code/test_shifter_via_intmul.py,
code/test_normalise.py, code/netcoding_gap.py, code/group_shifters.py,
code/formal_lower_bound.py, code/check_inequalities.py     the checks
verification/*.txt       recorded outputs of the checks
SHA256SUMS               checksums of all files above
```

## Reproducing

```bash
./run_all.sh
```

```bash
latexmk -pdf paper.tex
```

Requirements: Python 3.10 or later with numpy, scipy and sympy; a LaTeX
installation with TikZ. The recorded outputs were produced with Python 3.13,
numpy 2.5, scipy 1.18, sympy 1.14.

## What the scripts do and do not check

Four scripts build circuits gate by gate and test them, exhaustively for
small sizes and on random inputs for larger ones. Wherever the paper uses an
imported circuit, they insert a **stand-in** that computes the same function
with more gates (a radix-2 FFT network for F↑; schoolbook or Karatsuba
multiplication for C↑). Gates of the stand-in are counted separately from
gates of the reduction. The remaining scripts check identities and
inequalities and build no circuits.

So the scripts confirm that the reductions are correct and that their own
overhead is linear, as claimed. They do **not** test the imported theorems
and give no evidence about asymptotic size. In particular
`netcoding_gap.py` runs the network code of Theorem 5.1 edge by edge and
checks the counting steps on real circuit graphs, but the routing bound it
prints is above 1: with a stand-in multiplier of n² gates there is no gap,
and there should not be.

All checks passed in the recorded run:

| Script | Level | Result |
|--------|-------|--------|
| `test_intmul.py` | gates | Barrett estimate exhaustive for 14 primes; multiplier exhaustive for n ≤ 8 on both routes, random up to n = 32 / 64; the two-level bootstrap built and tested exhaustively for n ≤ 6 (convolution route) and n ≤ 4 (Fourier route) |
| `test_shifter.py` | gates | Theorem 4.2(b): exhaustive for n ≤ 12, random up to n = 256; overhead ≤ 6n + log n gates |
| `test_shifter_via_intmul.py` | gates | Theorem 4.2(a): exhaustive for n ≤ 9 on both routes |
| `test_normalise.py` | gates + identities | normalisation step of Corollary 3.6: leading-one detector and one-hot multiplication exhaustive for n ≤ 9; division and square-root identities for all operands with n ≤ 5. The Newton iterations are classical and are not built |
| `netcoding_gap.py` | network | Lemma 2.1 and Theorem 5.1 for n ≤ 512: degree ≤ 4, edge bound, the coding scheme simulated edge by edge (every k for n ≤ 64, a sample beyond), ball growth, averaging bound |
| `group_shifters.py` | identities | all translations in 11 groups; all affine maps for primes 3 ≤ p ≤ 17; all Möbius maps for primes p ≤ 11. No circuits are built |
| `formal_lower_bound.py` | identities | symbolic identity of Proposition 6.1 for n ≤ 20 |
| `check_inequalities.py` | inequalities | the elementary inequalities used in the proofs, for all n ≤ 300000 and selected larger n |

Remarks 3.7, 3.8 and 4.6 have no script.

## Limitations

- Conditional on unverified imports, as above.
- Asymptotic only; the imported constants are unspecified and no practical
  circuit is claimed.
- No statement about depth or about uniformity beyond Remark 3.4.
- Classical facts (Newton division, the Pippenger–Valiant bound on shifting
  graphs, the O(log n) flow–cut gap, Linnik's theorem) are cited, not
  reproved. Bibliographic details of the classical references were written
  from memory because the network policy blocked lookups; please check them
  before citing.
- No human expert has checked the note. A draft was read by a second,
  independent automated referee. It could not break the main theorems, found
  that the first proof of Corollary 3.6 omitted a normalisation step (now
  supplied, and tested by `test_normalise.py`), and found several statements
  in the abstract, introduction and verification section that claimed more
  than was shown (now corrected). The final text was not refereed again.
