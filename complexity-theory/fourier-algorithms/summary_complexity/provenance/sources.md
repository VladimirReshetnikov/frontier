# Sources and attribution boundary

Research snapshot: December 13, 2026 (America/Los_Angeles).

## 1. External theorem required by the main paper

**OpenAI math repository — The logarithmic exponent of finite Fourier transforms**

- Commit: `0a7d702ba75db81ba09de7600adeefcd637588c1`.
- Source path: `preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/intro.tex`.
- Source Git blob: `5d0343a0a117cea7ba9c545056d66532f8dc3422`.
- [Pinned source](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/intro.tex).

The paper imports only the acyclic upper bound and the exact low-rank
specialization of the robust batched lower bound. The source labels are
`thm:main` and `bch:uniform-robust`. The batch comprises arbitrary numbers of
equal-order finite abelian Fourier transforms over an admissible field.
The robust lower permits constants over the algebraic closure and uniquely
solvable binary linear feedback. It allows cross-block mixing. The source
also treats sparse errors and algebraic limits; the new input-mass theorem
does not assert those further extensions.

**Formalization scope document**

- Path: `lean/docs/379.md` in the same commit.
- Git blob recorded during inspection: `b1a856319056d10c922672e8dda0bb924355aaa4`.
- [Pinned scope document](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/379.md).

The finite Fourier section reports formal coverage of the upper, lower,
batched, and robust statements. This project did **not** rebuild or audit
all imported Lean proof terms. Reading a scope statement is not represented
as an independent proof-assistant verification.

## 2. Additional input for the rectangular appendix

**ProveIt — Universal Square-Root Complexity of Tensor Transforms: Bounded
local dimension, robust lower bounds, and a sharp rank-loss phase transition**

- Manuscript date: December 1, 2026.
- Repository snapshot: `734ca6d57353663146439e54b2dacb56b54c7079`.
- File Git blob: `975b2091ae587af4c4ef2babd0608a643e0151a0`.
- [Pinned source](https://github.com/VladimirReshetnikov/ProveIt/blob/734ca6d57353663146439e54b2dacb56b54c7079/docs/theorems/packages/theoretical-computer-science/exact-and-approximate-counting/ProveIt_Asymptotic_Complexity_2026-12-01/tensor_transform_classification/paper.tex).

Theorem 1.1 supplies the bounded invertible-factor classification used only
in Appendix A. Theorem 1.2 and its subsequent discussion already give the
plain singular-factor complexity law and its rank-loss phase transition.
Those statements are prior work, not new results of this paper.

The new main summary theorem and explicit speedup families require only
Source 1. The balanced square example also uses only Source 1: its hard
coordinate minor is an explicit Fourier batch.

## 3. Matroid terminology and known characterization

Karel Devriendt and Raffaella Mulas, **Uniform density in matroids, matrices
and graphs**, arXiv:2306.15267v3, February 2, 2026, Theorem 1.1.

- [Abstract](https://arxiv.org/abs/2306.15267).
- [Versioned full text](https://arxiv.org/html/2306.15267v3).

Uniform density and its equal-marginal basis characterization are known.
The manuscript proves the direction it uses directly and attributes the
concept. The new deduction is the circuit-cost consequence for rank
corrections, together with the explicit tensor family and hard minor.

## 4. User-supplied prior work

The available attachments were read for overlap, including the later-added
`dense_counts(2).zip`. Their extracted TeX files and the catalog are hashed
in `source_manifest.json`. They are not redistributed in this archive.

| Attachment | Topic used in the overlap screen |
| --- | --- |
| `feedback_sets(4).zip` | Weighted feedback-vertex-set counting |
| `long_paths(5).zip` | Long paths, cycles, and detours |
| `perfect_projection(5).zip` | Exact projected sampling and approximate counting |
| `sparse_outputs(3).zip` | Hitting Set and low-violation output profiles |
| `tour_spectra(6).zip` | Distinct Hamiltonian tour costs |
| `dense_counts(2).zip` | Exact permanent/Hamiltonian counts and structured matrices |
| `hexagon_complexity_catalog(5).tex` | Catalog of recent complexity results |

## 5. New proof boundary

The following arguments are developed in the delivered manuscript:

1. The exact surviving-column mass after any rank-b subtraction for repeated
   independent column types.
2. The matched summary-space/online-gate law obtained by combining that mass
   identity, binary input incidence, and the robust Fourier minor.
3. Transfer of the lower bound to arbitrary formal rational preprocessing and
   binary rational online gates, and to the real C1 model.
4. The exact binomial budget profile, entropy phase law, explicit one-sixth
   logarithmic saving, and every fixed saving exponent below one half.
5. Rank-relative robustness from uniformly dense columns, with an explicit
   balanced singular kernel and exact contraction/expansion accounting.
6. The rectangular tensor extension, relative to the separate prior theorem
   described above.

The elementary counting, differentiation, rank factorization, and entropy
tools are standard mathematics. The novelty claim concerns the resulting
combined statements and explicit complexity tradeoffs, subject to the finite
priority check in `novelty_screen.md`.
