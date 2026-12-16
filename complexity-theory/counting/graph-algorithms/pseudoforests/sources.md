# Sources and provenance

## External computational input (used, not verified here)

* Claude (Anthropic), *A 2^o(n) Time Algorithm for 3-SAT*, manuscript dated 26 October 2026, in the
  repository `anthropics/formal-math`, folder `eth` (file `paper.pdf`). Used: Definition 3
  ((K, lambda)-clique), Theorem A(a),(b) (orders K_l, exponents e_l, the algorithm with query
  access) and Theorem B (pieces with rho = 1/sqrt 2). Input 2.2 of the paper restates Theorem A(b)
  with `a = 0.85 sqrt(3 x_0 + 6)`.
* `anthropics/formal-math/eth/proof/PaperIndex.lean`: the index of Lean counterparts. Its head
  comment explains that the formal statements count operations of machines with query access whose
  steps may be arbitrary polynomial-time functions of a state of bounded size. Read on 13 December
  2026; the Lean project was not built for this manuscript.
* OpenAI, *The Exponential Time Hypothesis is False*, 25 October 2026, repository `openai/math`.
  Mentioned as an alternative input (Boolean tensor contraction, polynomial space). Not used in any
  proof here.

## Mathematical background

* Caracciolo, Jacobsen, Saleur, Sokal, Sportiello, *Fermionic field theory for trees and forests*,
  Phys. Rev. Lett. 93 (2004) 080601. The forest identity; the case C = empty of Theorem 3.3 is a
  combinatorial form of it.
* Chaiken, all-minors matrix tree theorem (1982). The cancellation of Lemma 5.1.
* Simoes-Pereira (1972), Matthews (1977): bicircular matroids. Gimenez and Noy (2006): hardness of
  the Tutte polynomial of bicircular matroids. Guo and Jerrum (arXiv:1808.09548): approximate
  counting of bases.
* Bjorklund, Husfeldt, Kaski, Koivisto (arXiv:0711.2585): subset convolution, used only in the
  baseline remark.
* Philip, Rai, Saurabh; Bodlaender, Ono, Otachi; Gowda, Lonkar, Panolan, Patel, Saurabh
  (arXiv:2009.13949): parameterized algorithms for pseudoforest deletion (decision).

## Recent work consulted for context and novelty

* M. Wu and M. Wang, *Counting Feedback Vertex Sets of All Sizes in Subexponential Time,
  Conditionally*, arXiv:2611.02548. Read through a web fetch on 13 December 2026: forest identity,
  block decomposition of the exterior sign, open problem on connected vertex sets. No mention of
  pseudoforests or bicircular matroids was found there.
* Manuscripts supplied with the project (OpenAI ChatGPT, December 2026): *Counting feedback vertex
  sets in subexponential parameterized time* (the pseudoforest question, Section 11.4), *Exact
  uniform sampling from projected solutions* (Section 15.3), *Listing the distinct costs of
  Hamiltonian tours*, and four others on different problems. None treats pseudoforests.
* Web searches on 13 December 2026 for subexponential counting of pseudoforests and for exact
  algorithms for the Tutte polynomial of bicircular matroids found no overlapping result. This is
  not a proof of priority.

## How the result was found

The expansion was first derived from a supercommutative Frobenius algebra of superdimension
3 - 2 = 1 (Appendix A), tested numerically, and then given the elementary proof of Section 3.
