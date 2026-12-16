# Sources and provenance

Prepared December 14, 2026. The paper's bibliography is the authoritative citation list.

## Requested monograph

Repository: https://github.com/VladimirReshetnikov/ProveIt

Inspected directory:
https://github.com/VladimirReshetnikov/ProveIt/tree/main/Analysis/FabiusFunction/docs/semi-formalized-research-frontiers/drafts/combinatorial-coefficient-calculus/Combinatorial_Coefficient_Calculus

Repository main resolved to commit `734ca6d57353663146439e54b2dacb56b54c7079`.

Canonical TeX Git blob: `a2ea75ba57d2fc7c2e83eedc81d0c03e8ab37890`.
Retrieved source size: 608637 bytes. The local bytes were checked using Git's blob-hash convention and match that identifier.

Fixed revision source:
https://github.com/VladimirReshetnikov/ProveIt/blob/734ca6d57353663146439e54b2dacb56b54c7079/Analysis/FabiusFunction/docs/semi-formalized-research-frontiers/drafts/combinatorial-coefficient-calculus/Combinatorial_Coefficient_Calculus/Combinatorial_Coefficient_Calculus.tex

Review focused on Chapters 5, 7, 11–15, 21–22, 32–33, together with the overall structure and related identities. It is not an exhaustive verification of all 38 chapters or the repository's Lean development. Source-specific claims are tied to this snapshot.

## Primary literature

1. Richard Arratia and Stephen DeSalvo, *Poisson and independent process approximation for random combinatorial structures with a given number of components, and near-universal behavior for low rank assemblies*, arXiv:1606.04642v2, July 4, 2016.
   https://arxiv.org/abs/1606.04642v2
   Full PDF inspected, especially Theorem 3.3 and Conjectures 3.6–3.8. The paper's corrections to the conjecture formulations refer only to this version.

2. Richard Arratia and Stephen DeSalvo, *On the largest part size of low-rank combinatorial assemblies*, Random Structures & Algorithms 63 (2023), 3–26.
   https://doi.org/10.1002/rsa.21132
   Publisher metadata and abstract inspected. The full published text was not used to infer the status or wording of the preprint's conjectures.

3. Leo Moser and Max Wyman, *An asymptotic formula for the Bell numbers*, Transactions of the Royal Society of Canada, Series III, 49, Section III (1955), 49–54.
   https://oeis.org/A000110/a000110_4.pdf
   Original scan identified through web retrieval. Full Bell asymptotics are classical; this paper supplies its own complete proof of the stated normalization and uniform remainder. A different Rutgers PDF named moser1955.pdf is not the Bell paper and was not used as such.

4. Bobbie Chern, Persi Diaconis, Daniel M. Kane, Robert C. Rhoades, *Closed expressions for averages of set partition statistics*, Research in the Mathematical Sciences 1, article 2 (2014).
   https://doi.org/10.1186/2197-9847-1-2
   The asymptotic section and Proposition 2 were inspected. Its normalization uses W(n+1), distinct from this paper's W(n).

5. Jerzy Grunwald and Grzegorz Serafin, *Explicit bounds for Bell numbers and their ratios*, arXiv:2408.14182 (2024).
   https://arxiv.org/abs/2408.14182
   Relevant for effective bounds and constants. This paper does not claim to improve those all-n constants.

6. Ira M. Gessel, *Lagrange inversion*, Journal of Combinatorial Theory, Series A 144 (2016), 212–249.
   https://doi.org/10.1016/j.jcta.2016.06.018
   https://arxiv.org/abs/1609.05988
   Full survey inspected selectively; Theorem 3.2.3 supplies a classical tree-polynomial antecedent.

7. Leonard M. Smiley, *Completion of a Rational Function Sequence of Carlitz*, arXiv:math/0006106.
   https://arxiv.org/abs/math/0006106
   The integral recurrence, polynomial coefficients, and virtual/Roman Stirling connection are established antecedents, not claimed here as newly discovered.

8. Edward A. Bender and E. Rodney Canfield, *Log-concavity and related properties of the cycle index polynomials*, Journal of Combinatorial Theory, Series A 74 (1996), 57–70.
   https://doi.org/10.1006/jcta.1996.0037
   Author-hosted manuscript: https://mathweb.ucsd.edu/~ebender/reprints/93.pdf
   Theorem 1 explicitly includes the initial 1 in the log-concavity hypothesis; this supplies the corrected citation for the monograph's intermediate lemma.

## Scope of novelty claims

The main finite inequalities, precise remainder formulations, lattice-aware correction, and general entire iteration theorem are proved explicitly in the paper and extend the requested monograph. The literature review establishes important antecedents and prevents attributing classical phenomena to this work. It is not an exhaustive global priority search for every precise formulation.
