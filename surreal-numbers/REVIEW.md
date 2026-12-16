# From the underlying ring to geometric tests

[Surreal numbers](README.md) · [Library](../README.md)

## Omnific integers

The five papers use different finiteness assumptions. A finite tuple, a set of generators and the full proper class must be kept separate.

1. [Polynomial towers](omnific-integers/omnific_towers/omnific_towers.pdf) place each finite tuple in finitely many polynomial extensions. This gives a setting for specializing a finite system even though a single support can meet infinitely many scales.
2. [Refinement](omnific-integers/omnific_refinement/omnific_refinement.pdf) asks whether an equality of two products has a common rectangular refinement. Check the constant domain and each relevant convex quotient separately. The divisor-class calculation concerns the quotient by series supported away from zero.
3. [Common multiples](omnific-integers/omnific_intersections/omnific_intersections.pdf) classify finite intersections of nonzero principal ideals by their multiplier rings. The possible nonprincipal modules distinguish cofinality in a subgroup from approach to zero in the quotient. This is additional information beyond a factorization square.
4. [Matrix groups](omnific-integers/omnific_matrix_groups/omnific_matrix_groups.pdf) distinguish the factorization of set-sized images through constants in rank at least three from free quotients in rank two. A claim about set-sized images has no implication for maps into arbitrary proper-class groups.
5. [Shear lengths](omnific-integers/omnific_lengths/omnific_lengths.pdf) use ranks of differential forms on polynomial loops to certify word length. A matrix can have long words even when all homomorphisms to small groups factor through constants. Thus the quotient theorem and long-factorization examples can hold simultaneously.

## Distance geometry

[Recovery from an unlabelled graph](distance-geometry/surcomplex_distance_graphs/surcomplex_distance_graphs.pdf) starts with injective edge maps. [Automatic rigidity](distance-geometry/surcomplex_rigidity/surcomplex_rigidity.pdf) removes the injectivity assumption for the monomial graph by preventing local folds. Use the second proof for the stronger self-map theorem. The first still supplies independent tests involving the Gaussian omnific lattice, two directions and other distance sets. [Three-space](distance-geometry/surreal_space_rigidity/surreal_space_rigidity.pdf) requires the geometry of a link around an edge. A restriction to planes alone would leave compatibility of the images of different planes unresolved.

[Near-isometries](distance-geometry/surcomplex_extensions/surcomplex_extensions.pdf) prescribe relative error in an infinitesimal ideal. Their tests on sets of two, four or six points depend on the ideal. The radical enlargement and the extra proper-class obstructions cannot be inferred from preservation of exact monomial edges.

## A check on the coloring limit

The [separated-scales paper](distance-geometry/surcomplex_coloring/surcomplex_coloring.pdf) gives a recursion for finite palettes. Write $U$ for the real unit-distance graph and $f(b)=\chi_b(U)$. Finite-target equivalence permits the Kneser graph test, so $k$ scales cost $f^{\,k}(b)$. It would be invalid to transfer a clique backwards through this equivalence. Two scales already distinguish the clique numbers of the exact graph and the lexicographic product.

The new uniform estimate uses $t=lq+r$ and disjoint palettes to obtain $f(t)\le A t+D$ where $A=f(q)/q$ and $D$ is the largest remainder cost after subtracting $Ar$. Iteration bounds every starting multiplicity by the same geometric error after normalization. Thus the $k$th root of $f^{\,k}(b)/b$ converges uniformly in $b$, including multiplicities selected after $k$. Convergence of the unrooted normalized iterates in the stated corollary requires finite attainment of the fractional infimum. No such attainment is assumed for the root limit.

The calculation uses the paper’s finite-target theorem and density identity as inputs. The survey compares the dependencies of the algebraic and geometric papers without certifying their external inputs.
