# Source review and attribution

Reviewed on December 14, 2026.

## Canonical monograph

Repository: <https://github.com/VladimirReshetnikov/ProveIt>

Reviewed commit: `734ca6d57353663146439e54b2dacb56b54c7079`

Canonical source blob: `a2ea75ba57d2fc7c2e83eedc81d0c03e8ab37890`

Path:

```text
Analysis/FabiusFunction/docs/semi-formalized-research-frontiers/drafts/combinatorial-coefficient-calculus/Combinatorial_Coefficient_Calculus/Combinatorial_Coefficient_Calculus.tex
```

[Pinned canonical source](https://github.com/VladimirReshetnikov/ProveIt/blob/734ca6d57353663146439e54b2dacb56b54c7079/Analysis/FabiusFunction/docs/semi-formalized-research-frontiers/drafts/combinatorial-coefficient-calculus/Combinatorial_Coefficient_Calculus/Combinatorial_Coefficient_Calculus.tex)

The adjacent `PROVENANCE.md` and `FORMALIZATION_STATUS.md` were also consulted. The provenance document distinguishes the evolving canonical TEX source from the historical retained PDF, so source comparisons use theorem labels rather than old PDF page numbers. The repository was not modified, and the source's proof-assistant status was not independently recompiled.

## Source anchors

| Monograph label | Role in this continuation |
|---|---|
| `thm:merged-good` | Lagrange–Good coefficient extraction, specialized here into a separable determinant factorization |
| `thm:bell-poly-egf` | Scalar Bell-profile normalization |
| `thm:stirling-row-log-concavity` | Scalar real-rootedness context |
| `thm:mod-h-structure` | Block congruence criterion sharpened by the prime-by-prime certificates |
| `thm:inverse-bell-coeff` | Positive inverse-coefficient majorants after a sign change |
| `thm:associahedral-inversion` | Tree-profile interpretation and analytic coefficient-budget optimization |
| `thm:bell-log-shape` | Normalized Bell log-concavity proof repaired in the appendix |

## Main prior ingredients

The paper's bibliography gives complete references and primary-source URLs.

- Lorentz, Tringali, and Yan, *Multivariate delta Gončarov and Abel polynomials* (2017): the nondegenerate separable Abel determinant formula is prior work.
- Al Ahmadieh, *On the fibers of the principal minor map and an application to stable polynomials* (2026; preprint 2023): general matrix stability classification. The paper gives a short specialized proof for real Z-matrices.
- Bernardi and Morales, *Counting trees using symmetries* (2014): multitype tree and forest enumeration.
- Avena and Gaudillière, *Two applications of random spanning forests* (2018): determinantal forest-root distributions.
- Komatsu and Young, *Exact p-adic valuations of Stirling numbers of the first kind* (2017), and Adelberg, *The p-adic analysis of Stirling numbers via higher order Bernoulli numbers* (2018): established valuation literature. The claims here are not based on an assertion that these papers lack comparable formulas.
- van der Hoeven, *Majorants for formal power series* (2003), and the references in the paper: classical positive-majorant methods. The geometric quadratic inverse is explicitly attributed as classical.
- Hansen, *On log-concave and log-convex infinitely divisible sequences and densities* (1988): the Bell/Touchard proof repair specializes a classical recurrence method.

These citations delimit the novelty claim: this is a proved continuation and improvement of the reviewed monograph, with explicit structural, arithmetic, and optimization results. It is not an assertion that every corollary is historically unprecedented.
