# Source manifest

Checked December 13, 2026. URLs identify primary sources rather than search
summaries. This document records the interfaces used by the new proofs; it
does not certify the external proofs or establish exhaustive priority.

## 1. Numerical asymptotic-rank input

Josh Alman, Mateusz Michałek, and Virginia Vassilevska Williams,
*Upper and lower bounds for the universal asymptotic rank exponent*,
Hexagon 2611.01211v1.

- Versioned record: https://hexagonmath.org/2611.01211v1
- Primary paper: https://hexagonmath.org/pdf/2611.01211v1
- Theorem 1.1: over every field, the universal exponent lies between
  2/sqrt(3) and 10161/8503.
- Definition (1.1) uses ordinary exact rank over the indicated field.
- Theorem 1.1 explicitly gives fixed-power rank bounds with arbitrary positive
  slack; Lemma 2.7 addresses algebraic-extension descent.

The paper's versioned statement applies over Q, which is essential for
enumerating and verifying rational certificates. Its proof and finite
geometric certificates were not replayed. The numerical constant is an
external input, not a new claim of this manuscript.

The record header says November 29, the deposit history November 27, and
the manuscript November 26. Use the stable version identifier. A targeted
freshness search found no later published universal upper bound; a recent
Euclidean-prices paper still cites this bound. This is not an exhaustive
freshness guarantee.

## 2. Exact integer arithmetic

OpenAI, *The logarithmic exponent of integer multiplication on tapes*,
November 24, 2026 edition.

Pinned repository revision:

    0a7d702ba75db81ba09de7600adeefcd637588c1

- Introduction and theorem:
  https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/intro.tex
- Paper:
  https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/paper.pdf

The introductory theorem supplies one fixed deterministic multitape machine
with time t (1+log t)^(1/2+o(1)) and O(t) visited cells. The same manuscript
supplies exact division. These are the interfaces used in the bit bound.

The older September integer-multiplication work has a different logarithmic
exponent. The present paper does not describe that older Lean development as
a formalization of the sharper November theorem.

## 3. Product-domain convolution and rank transfer

Cornelius Brand, Radu Curticapean, Baitian Li, and Kevin Pratt,
*Faster Convolutions: Yates and Strassen Revisited*, SOSA 2026,
328–339, DOI 10.1137/1.9781611978964.25.

- Primary full text: https://arxiv.org/html/2505.22410v1
- PDF: https://arxiv.org/pdf/2505.22410
- Publisher: https://epubs.siam.org/doi/10.1137/1.9781611978964.25

Section 2.1 treats arbitrary rational base tensors and exact coordinatewise
products, not only function-indicator convolutions. Rank lifting and Yates
evaluation are established methods. The present contribution adds finite-state
and spatial coupling; it does not claim those base methods as new.

## 4. Kronecker scaling beyond strict powers

Andreas Björklund, Petteri Kaski, Tomohiro Koana, and Jesper Nederlof,
*Kronecker Scaling of Tensors with Applications to Arithmetic Circuits and
Algorithms*, ICALP 2026, LIPIcs 374:36,
DOI 10.4230/LIPIcs.ICALP.2026.36.

- Conference article:
  https://drops.dagstuhl.de/storage/00lipics/lipics-vol374-icalp2026/html/LIPIcs.ICALP.2026.36/LIPIcs.ICALP.2026.36.html
- Full version: https://arxiv.org/html/2504.05772v1

This work already uses small sums of restrictions of fixed powers,
heterogeneous products, and all-output bilinear evaluation in specific
families. Our boundary method fits within that broad methodology. The
finite-palette criterion, the arbitrary finite-state and spatial classes,
the binary class-exponent equality, and exact linear storage are the
specific statements established here.

## 5. Arithmetic circuits versus rank

Cornelius Brand, Radu Curticapean, Petteri Kaski, Baitian Li, Ian Orzel,
Tim Seppelt, and Jiaheng Wang,
*Beyond Bilinear Complexity: What Works and What Breaks with Many Modes?*,
CCC 2026, LIPIcs 383:11, DOI 10.4230/LIPIcs.CCC.2026.11.

- Primary article:
  https://drops.dagstuhl.de/storage/00lipics/lipics-vol383-ccc2026/html/LIPIcs.CCC.2026.11/LIPIcs.CCC.2026.11.html

This is background for the established bilinear rank/circuit correspondence
and the warning that higher-order multilinear problems differ. The new paper
gives its own elementary bilinearization proof for the exact lower-bound
interface it needs.

## 6. Planar separators

Richard J. Lipton and Robert Endre Tarjan,
*A Separator Theorem for Planar Graphs*,
SIAM Journal on Applied Mathematics 36(2), 177–189 (1979),
DOI 10.1137/0136016.

- Primary publisher: https://epubs.siam.org/doi/10.1137/0136016
- Accessible paper reproduction:
  https://www.cs.princeton.edu/courses/archive/fall06/cos528/handouts/sepplanar.pdf

The classical theorem gives a separator of at most 2 sqrt(2n) vertices
and pieces of size at most 2n/3. The new paper proves the recursive edge-cut
consequence, retaining separator vertices as physical singleton sites.

## 7. User repositories and supplied papers

The initial investigation inspected the GitHub catalog:

https://github.com/VladimirReshetnikov/ProveIt/tree/main/docs/theorems/web

and primary algorithm inputs in:

- https://github.com/openai/math
- https://github.com/anthropics/formal-math

The final proofs do not use a SAT algorithm, the Boolean contraction theorem,
or ETH's falsity as a black box. They use the two numbered numerical inputs
above and the classical planar separator result.

The following supplied manuscripts were read to avoid repeating their results:

| Attachment | Main subject | Relation to this paper |
|---|---|---|
| tour_spectra(5).zip | Tour-cost spectra | Different graph optimization/output problem |
| feedback_sets(3).zip | Exact parameterized feedback-set counts | Different sparsification and counting reduction |
| perfect_projection(4).zip | Exact uniform sampling from projections | Different oracle and sampling problem |
| long_paths(4).zip | Parameterized long-path algorithms | Different graph-path reduction |
| sparse_outputs(2).zip | Hitting Set and low-violation counting | Different Boolean-output engine |
| hexagon_complexity_catalog(4).tex | Recent complexity-result inventory | Locator for the universal-rank input |
| dense_counts(1).zip | Dense structured permanents, Hamiltonian sums, graceful labellings | Uses symmetric/exterior transfers and Boolean contraction; no direct finite-state bilinear theorem overlap found |

The last attachment was supplied during preparation and incorporated in the
comparison. None of these attachments is used as an unproved lemma in the
new argument.

## 8. Verification status

Two independent finite checkers were run with exact arithmetic. The paper
contains the asymptotic proofs and quantifiers. No Lean/Rocq proof, external
rank-certificate replay, or practical universal-rank compiler is supplied.
The novelty claim is limited to the proved structural extension and joint
guarantees compared with located sources.
