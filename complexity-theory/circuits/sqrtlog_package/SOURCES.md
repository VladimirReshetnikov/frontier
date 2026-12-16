# Sources and provenance

Date of access for everything below: 14 December 2026.

## Imported statements

Repository: `https://github.com/openai/math`, commit
`0a7d702ba75db81ba09de7600adeefcd637588c1` (shallow clone of the default branch).

Manuscript: `preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/`
(LaTeX source in `build/`, compiled `paper.pdf`).

| Used here as | Source label (file) | Number in `paper.pdf` | How it is used |
|--------------|---------------------|-----------------------|----------------|
| Hypothesis F↑ | `thm:main` (`build/intro.tex`), upper bound, J = 1 | Theorem 1.1 | Theorem 3.3 (first route), Theorem 4.2(a), Proposition 4.4, Theorem 5.1 |
| Hypothesis C↑ | `thm:conv` (`build/packing.tex`) | Theorem 7.1 | Theorem 3.3 (second route), Theorem 4.2(b), Remark 3.7 |
| Hypothesis C↓ | `cor:conv-exponent` (`build/grids.tex`), lower bound, J = 1 | Corollary 8.2 | Proposition 6.1 |

The circuit conventions quoted in Section 2.2 of the note (linear gates
`au+bv` with arbitrary constants, outputs that select and scale one value;
binary division-free arithmetic circuits whose size includes multiplications
by prescribed scalars) are taken from `build/intro.tex` and
`build/packing.tex`.

Verification status as reported by the repository itself, in
`lean/docs/130.md` and the manuscript's `README.md`: the Lean development
"includes the upper and lower bounds for individual Fourier transforms and for
batches of transforms". The polynomial-multiplication theorem and its
corollary are not mentioned there. I did not build or inspect the Lean code.

Other statements from the same repository that are mentioned but not used as
hypotheses:

- `preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/`:
  Theorem 1.1 (multitape multiplication in time n(1+log n)^(1/2+o(1))),
  Theorem 1.2 (lower bound under variable-count Weak ETH), Corollary 6.1
  (division and square root on tapes), and the sentence in `build/history.tex`
  reporting that two constructions (arXiv:2610.09367, arXiv:2610.10108)
  exhibit undirected networks where coding exceeds fractional routing.
- `preprints/Integer-multiplication-below-n-log-n-September-23-2026/`.

## Novelty search

Searched for Boolean-circuit statements about multiplication, shifting,
barrel shifters, routing, permutation or switching networks, network coding
and multiple unicast in:

- `openai/math` at the commit above: preprint titles, and the full source of
  the three manuscripts named above;
- `https://github.com/anthropics/formal-math`, commit
  `6bb031d7ecd6f25331359cd20e5d4333f389da9b` (project list and READMEs);
- `https://github.com/VladimirReshetnikov/ProveIt`, commit
  `734ca6d57353663146439e54b2dacb56b54c7079`, directory `docs/theorems`
  (`RESULTS.md`, `README.md`, the `web/` catalogue);
- the four catalogue files supplied with the request
  (`hexagon_catalog.tex`, `hexagon_complexity_catalog.tex`, `highlights.tex`,
  `proveit_consequential_results.tex`).

Nothing matching was found. Closest related items:

- ProveIt package `tensor_transform_classification` (in
  `docs/theorems/packages/theoretical-computer-science/`): linear-circuit
  complexity of Kronecker products of bounded-size matrices, conditional on
  the same Fourier theorems. This is why the note makes no claim about
  Kronecker powers.
- Hexagon catalogue entry C06, T. S. Tomar, *Lower bounds for inner product
  and Kronecker powers* (2612.00225v1): Kronecker powers of 2×2 matrices.
  Known to me only through the catalogue entry.

Not accessible from this environment (requests refused by the network proxy):
`hexagonmath.org`, `arxiv.org`. Papers hosted only there were not read. This
includes the two network-coding papers cited by the tape preprint.

## Classical references

Schönhage–Strassen (1971), Harvey–van der Hoeven (2021), Pippenger–Fischer
(1979), Pippenger–Valiant (1976), Li–Li (2004), Adler–Harvey–Jain–Kleinberg–
Lehman (2006), Afshani–Freksen–Kamma–Larsen (2019), Leighton–Rao (1999),
Linial–London–Rabinovich (1995), Linnik (1944), Xylouris (2011), Barrett
(1986), Bennett (1973), Knuth vol. 2, Wegener (1987), Brent–Zimmermann (2010),
Farhadi–Hajiaghayi–Larsen–Shi (2019), Asharov–Lin–Shi (2021).

The entries for Adler et al. and Afshani et al. follow the bibliography of the
tape preprint. The others were written from memory and could not be checked
online; verify volume and page numbers before reuse. How each is used:

- Pippenger–Valiant and the flow–cut gap (Leighton–Rao, Linial–London–
  Rabinovich, Adler et al.) are cited for context only. No proof in the note
  depends on them; Theorem 5.1 proves its routing bound directly.
- Linnik's theorem is used in the first proof of Theorem 3.3 to get a prime
  p ≡ 1 (mod 2^a) of size n^O(1). The second proof (from C↑) uses only
  Bertrand's postulate.
- Newton-iteration division (Knuth, Wegener, Brent–Zimmermann) is used in
  Corollary 3.6 and is not reproved.
- The description of the Afshani–Freksen–Kamma–Larsen theorem follows the
  tape preprint ("an Ω(n log n) multiplication lower bound for Boolean
  circuits with bounded fan-in and fan-out", assuming the conjecture) and my
  recollection that their hard instance is the shift function.
