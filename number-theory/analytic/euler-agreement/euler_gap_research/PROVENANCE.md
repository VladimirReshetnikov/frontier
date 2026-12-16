# Mathematical source and dependency record

## Repository source consulted

- Repository: https://github.com/VladimirReshetnikov/ProveIt
- Directory: https://github.com/VladimirReshetnikov/ProveIt/tree/main/Analysis/GeneralizedRiemannHypothesis/
- Article file: https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Article/sections/eul.tex
- Fetched file blob SHA: `de7f8e1e0b33c3cda86add7620032908c2f41f3c`.
- Relevant labels: `eul:thm:cubic` (sharp dimension-three theorem), `eul:sec:open` (higher-dimensional open problem, item 3; abelian matching problems, item 1), `rec:lem:chist` (histogram method), `rec:eq:cgram` (smoothed Fourier-norm GRH inequality).

## Prior literature

- K. Martin and N. Walji, *Distinguishing finite group characters and refined local-global phenomena*, Acta Arithmetica 179 (2017), 277–300. https://arxiv.org/abs/1607.07586 — Proposition 1.1 and surrounding discussion: trace disagreement bound and its sharpness.
- C. S. Rajan, *On strong multiplicity one for automorphic representations*, J. Number Theory 102 (2003), 183–190. https://arxiv.org/abs/math/0210235 — background, not a dependency of the new proofs.

## Dependency map

- Integral-moment lemma: compact-group complete reducibility, Schur orthogonality, tensor products of virtual representations, Haar full support and Cauchy–Schwarz.
- Joint projective quotient: equality case of the triangle inequality for unitary eigenvalues, Haar quotient measure, Newton identities.
- Dyadic obstruction: Cauchy's theorem; odd-degree refinement: Sylow conjugacy. Sharpness: explicit signed shift/phase matrices.
- Artin density: finite image of continuous complex representations of profinite groups, Chebotarev; sharpness over Q additionally uses Shafarevich's solvable inverse Galois theorem.
- Abelian result: elementary finite abelian duality and character orthogonality.
- Prime-window result: repository inequality `rec:eq:cgram` under Dirichlet GRH, plus the low-norm positive minorant constructed in this note.

The note does not assume RH for nonabelian L-functions. It makes no claim of independent kernel verification of the upstream Dirichlet GRH proof. The targeted search is not an exhaustive priority investigation. The sharp dyadic trace examples and general trace bound have prior literature; the research contribution proposed here is their complete-factor rigidity, the fourth-moment isolation gap, the mixed-exponent abelian classification, and the finite prime-window test.
