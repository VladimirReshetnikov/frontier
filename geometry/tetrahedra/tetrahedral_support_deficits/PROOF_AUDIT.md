# Proof audit

## Geometric chain

1. Lemma 2.1: existence of a minimum tetrahedron and facet-centroid contact via one-facet tilt. Normalize to P subset K subset -3P and m(K)=27|P|. Opposite support tetrahedron yields L>=3, V(P,P,K)=L|P|, hence r>=L.
2. Lemmas 3.1--3.3: zero-sum supporting-normal volume formula, mixed-area competitor, exact arc vector sums. The latter uses planar projected lower chains and mixed area of a segment with a planar support face. Ties are handled by perturbation and continuity rather than by arbitrary endpoint-atom assignment.
3. Theorem 3.4: three arcs yield the corner cubic T, giving r^3>=27T. The strict-admissibility case uses unique minima; general admissibility follows by moving points towards the omitted vertex while lowering their role coordinate and then taking the limit.
4. Corollary 3.5: one-contact inequality with two vertices. Every positive off-diagonal entry xi_ij is at most r^3/[27(1+a_i)], since another off-diagonal entry is nonnegative by the row sum and xi_ij<=1. Summing bounds gives (1+a_i)^2<=r^3/9.
5. Theorem 4.1 (new): h_K-h_P is nonnegative and is subadditive on each closed normal-edge cone because h_P is linear there. For polytopal approximants Q with perturbed unique minimizers, arc sums give lower bounds for V(K,P,Q)-V(P,P,Q). Limit Q->K gives r>=L+sum M_ij. Each M_ij is bounded below using any known point in K and the product a_i a_j-xi_ij xi_ji. Only the three arcs between the retained contacts are used in the certificate.
6. Proposition 5.1: finite real-variable statement; ordered depths and r<R imply s>=3/2, s+a_2>=2, s<=R-1, a_3<=min(a_2,R-1-s). Together with one-contact bounds and row sums these place the 9 explicit coordinates inside the root box and justify every contraction.
7. Section 6: full binary tree proves every feasible array gives either a corner T>=R^3/27 or a support-deficit lower bound >=R. In both cases r<R is contradicted. Rational arithmetic throughout the independent verifier.
8. Section 7: cube has minimum enclosing tetrahedron volume 9/2 times its volume, by root-vector determinant decomposition and AM-GM; establishes the lower endpoint.

## Checked independently by the verifier

- Header and allowed target range, complete tree, valid split and strategy tokens, every leaf, exact outward interval contractions.
- Each real-box split covers its contracted parent. Empty intervals are justified by necessary constraints, not by sampling.
- All six nonnegative lower bounds on G and the exact cubic threshold for every named corner strategy.
- Three support-deficit terms, including sign-aware product bounds, and the exact gap threshold.
- All tokens consumed and no branch remaining. The two provided trees passed in Python. Main counts: 1,165,003 splits; 6,309 empty, 140,196 gap, 1,018,499 corner leaves; maximum depth 50.

## Trust boundary and unsuccessful searches

The geometric proofs, standard mixed-volume identities, and soundness of interval updates are explained in the paper and are not formalized. The Python code does not trust the search heuristic or its computation of candidate scores. The C++ generator's partial output on failure is not a certificate. No result beyond R=13/4 is claimed; R=105/32 exceeded the preset node limit, and R=33/10 encountered an unresolved box at the depth limit. The prior two reports were read from their TeX source, README and audit; the new proof rederives all needed geometry and does not depend on their numerical claims or verification outputs.

## Sources

Supplied archives: `tetrahedral_mixed_area_competitors(1).zip` and `tetrahedral_normal_skeleton(1).zip` (full TeX source and proof/audit materials inspected). Targeted web literature search: Galicer, Merzbacher and Pinasco, arXiv:1707.03246 and journal record, whose introduction discusses the unknown three-dimensional constant and parallelepipeds. Other classical citations (Chakerian, Kanazawa, Lassak, Schneider) are inherited from the supplied reports; the needed mathematical identities and cube proof are stated or reproved in the text. No exhaustive literature or novelty-priority audit is claimed.
