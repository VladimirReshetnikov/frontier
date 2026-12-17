# From the underlying ring to geometric tests

[Surreal numbers](README.md) · [Library](../README.md)

## Omnific integers

The original five algebra papers use different finiteness assumptions. A finite tuple, a set of generators and the full proper class must be kept separate.

1. [Polynomial towers](omnific-integers/omnific_towers/omnific_towers.pdf) place each finite tuple in finitely many polynomial extensions. This gives a setting for specializing a finite system even though a single support can meet infinitely many scales.
2. [Refinement](omnific-integers/omnific_refinement/omnific_refinement.pdf) asks whether an equality of two products has a common rectangular refinement. Check the constant domain and each relevant convex quotient separately. The divisor-class calculation concerns the quotient by series supported away from zero.
3. [Common multiples](omnific-integers/omnific_intersections/omnific_intersections.pdf) classify finite intersections of nonzero principal ideals by their multiplier rings. The possible nonprincipal modules distinguish cofinality in a subgroup from approach to zero in the quotient. This is additional information beyond a factorization square.
4. [Matrix groups](omnific-integers/omnific_matrix_groups/omnific_matrix_groups.pdf) distinguish the factorization of set-sized images through constants in rank at least three from free quotients in rank two. A claim about set-sized images has no implication for maps into arbitrary proper-class groups.
5. [Shear lengths](omnific-integers/omnific_lengths/omnific_lengths.pdf) use ranks of differential forms on polynomial loops to certify word length. A matrix can have long words even when all homomorphisms to small groups factor through constants. Thus the quotient theorem and long-factorization examples can hold simultaneously.

### From finite families to countable intersections

The [monograph on divisors and syzygies](omnific-integers/omnific_divisors_syzygies/omnific_divisors_syzygies.pdf) returns to Questions 1 and 3 of Paper III. Two distinctions matter when using its results.

- For nonzero principal fractional ideals, every nonempty set-indexed intersection is nonzero. A proper class of conditions can force zero. Monomial families retain the finite list of types. By contrast, Theorem B constructs countable intersections from dyadic cyclotomic factors. At a fixed scale, the examples are classified by subsets of the positive integers up to finite symmetric difference. All have the same multiplier ring. This classifies that family and leaves the general countable case open.
- A line reduces to a scalar ideal. Theorem C gives higher-dimensional examples where the lattice of integral points is indecomposable, even though certain monomial hyperplanes split. A determinant line alone cannot recover those generators.

[Section 5](omnific-integers/omnific_divisors_syzygies/omnific_divisors_syzygies.pdf#page=21) addresses Question 5 of Paper V. Bounding the rank of each unipotent factor minus the identity interpolates between shears and unrestricted unipotents. The stated spectrum concerns the rank of a differential form on loops. Exact lengths for individual matrices are a separate question.

### Sums of squares and polynomial towers

[Paper I](omnific-integers/omnific_towers/README.md) places finite tuples in polynomial extensions. The [squares paper](omnific-integers/omnific_squares/omnific_squares.pdf) needs a converse control on representations. A short sum of squares in the larger series ring must give one in the polynomial ring for the specific series in Theorem B. The paper uses germs at a cut to obtain this implication.

The supplied notes abbreviate the polynomial statement. Exact preservation holds in the ring without infinitesimal terms. Over the omnific integers the constant term must be integral, and its own square length can raise the minimum. For example, the polynomial $7$ is a single real square but requires four integer squares. For the zero-constant quadratic forms used to prove infinite Pythagoras number, this issue disappears. The one-scale criterion in Theorem D uses an external polynomiality theorem.

The [monograph log](omnific-integers/omnific_divisors_syzygies/verification_output.txt) and [squares log](omnific-integers/omnific_squares/check_output.txt) record finite checks supplied with the manuscripts. Neither is a formal verification of the general theorems.

### Why the support of the summands matters

The [finite-support sequel](omnific-integers/square-lengths/square_lengths.pdf) addresses the last section of the squares paper. A finite input with real exponents has the same length whether the summands may use infinite supports or must remain finite. In particular, $n$ positive monomials with rationally independent positive real exponents need exactly $n$ squares. The proof uses the polynomial presentation from [Paper I](omnific-integers/omnific_towers/README.md) to remove infinite series, then smoothness of a diagonal hypersurface to rule out shorter representations. The finite-ring Pythagoras result needs only the second part and the Newton polytope argument.

Two uses of the Motzkin polynomial lead to different answers. On the infinite series of Theorem B in the first paper there is no representation. On two monomials with independent real exponents the length is three. The lower bound comes from [two-square descent](omnific-integers/square-lengths/square_lengths.pdf#page=5), which allows a single doubling of exponents to test all fractional powers. A translated ternary Motzkin form gives a [different obstruction](omnific-integers/square-lengths/square_lengths.pdf#page=7) that survives all root extractions.

For surreal exponents across several scales, a representation in the full ring can be much shorter. The [layer formula](omnific-integers/square-lengths/square_lengths.pdf#page=8) takes a maximum over scales. Each step rotates the constant vector to agree with the representation already built below it. This gives the exact [denominator threshold](omnific-integers/square-lengths/square_lengths.pdf#page=11) for finite supports in terms of layer lengths. There is no general bound here on the root degrees needed for three or more squares.

### How large a common power is enough?

The [bivariate paper](omnific-integers/power-substitutions/power_substitutions.pdf) asks whether a polynomial nonnegative on the positive orthant becomes a sum of squares after raising both variables to the same integer power. A possible counterexample must have, after removing squares, at least two curves $X^pY^q=c>0$ with independent exponent vectors on which the entire remainder restricts to a single monomial. The proof builds local Gram matrices on strips and glues them by weighted approximation in rational powers. It permits arbitrary zeros inside the orthant. A [separate case analysis](omnific-integers/power-substitutions/power_substitutions.pdf#page=9) settles all inputs of degree at most two in each variable with at most four squares.

The [simultaneous approximation theorem](omnific-integers/power-substitutions/power_substitutions.pdf#page=12) uses the factor $(z-w)^2$ to change a symmetric Gram kernel while fixing its diagonal polynomial. A single product controls the boundary roots. The remaining terms are tested by values and derivatives at those roots. A gap between the least and greatest surviving powers excludes a bounded functional. The [four-edge family](omnific-integers/power-substitutions/power_substitutions.pdf#page=21) shows that this criterion goes beyond the earlier width estimates.

The unrestricted real case remains unresolved here. In the [remaining configurations](omnific-integers/power-substitutions/power_substitutions.pdf#page=22) the dimension of the space of bounded functionals stays bounded as the root grid is refined. Some local choices of Gram matrices really are incompatible with a global approximation, even for a polynomial that already has a two-square representation. The [scaled Motzkin family](omnific-integers/power-substitutions/power_substitutions.pdf#page=11) shows why testing larger and larger powers has a limitation. Even in degree six the first successful power is unbounded, with eight squares sufficient for each member. An infinitesimal parameter produces a counterexample over a non-Archimedean real closed field. The limiting argument over the reals only excludes a prescribed finite list of powers.

## Distance geometry

[Recovery from an unlabelled graph](distance-geometry/surcomplex_distance_graphs/surcomplex_distance_graphs.pdf) starts with injective edge maps. [Automatic rigidity](distance-geometry/surcomplex_rigidity/surcomplex_rigidity.pdf) removes the injectivity assumption for the monomial graph by preventing local folds. Use the second proof for the stronger self-map theorem. The first still supplies independent tests involving the Gaussian omnific lattice, two directions and other distance sets. [Three-space](distance-geometry/surreal_space_rigidity/surreal_space_rigidity.pdf) requires the geometry of a link around an edge. A restriction to planes alone would leave compatibility of the images of different planes unresolved.

[Near-isometries](distance-geometry/surcomplex_extensions/surcomplex_extensions.pdf) prescribe relative error in an infinitesimal ideal. Their tests on sets of two, four or six points depend on the ideal. The radical enlargement and the extra proper-class obstructions cannot be inferred from preservation of exact monomial edges.

## A check on the coloring limit

The [separated-scales paper](distance-geometry/surcomplex_coloring/surcomplex_coloring.pdf) gives a recursion for finite palettes. Write $U$ for the real unit-distance graph and $f(b)=\chi_b(U)$. Finite-target equivalence permits the Kneser graph test, so $k$ scales cost $f^{\,k}(b)$. It would be invalid to transfer a clique backwards through this equivalence. Two scales already distinguish the clique numbers of the exact graph and the lexicographic product.

The new uniform estimate uses $t=lq+r$ and disjoint palettes to obtain $f(t)\le A t+D$ where $A=f(q)/q$ and $D$ is the largest remainder cost after subtracting $Ar$. Iteration bounds every starting multiplicity by the same geometric error after normalization. Thus the $k$th root of $f^{\,k}(b)/b$ converges uniformly in $b$, including multiplicities selected after $k$. Convergence of the unrooted normalized iterates in the stated corollary requires finite attainment of the fractional infimum. No such attainment is assumed for the root limit.

The calculation uses the paper’s finite-target theorem and density identity as inputs. The survey compares the dependencies of the algebraic and geometric papers without certifying their external inputs.

## What does a finite coloring have to contain?

[Ramsey theory at separated surreal scales](distance-geometry/ramsey-scales/ramsey_scales.pdf) extends the graph question to constraints on ordered simplices. The restriction to at most $n$ vertices in dimension $n$ leaves a circle on which one vertex can move while preserving every other distance. After projection the errors at distinct residues are pairwise orthogonal. Averaging along the circle replaces one factor at a time. Pairwise orthogonality alone would not imply independence of all the errors.

The proof uses OpenAI’s algebraic-plane character theorem. The bound for equilateral triangles in real three-space has two parts. A shared face of two tetrahedra gives a density bound of $11/26$, enough to exclude seven colors at two separated surreal scales. [The integer certificate](distance-geometry/ramsey-scales/verify_triangle.py) checks the stronger kernel estimate yielding $133/333$. It uses a second-derivative bound between the grid points. The seven-color theorem does not require this computation.

[Which triangles are Ramsey over the surreal numbers?](distance-geometry/ramsey-triangles/ramsey_triangles.pdf) fixes the triangle and allows dimension to grow with the color count. When one leg is infinitesimal, standard parts at the largest scale can erase its direction. Two triangles with the same collapsed image can therefore have opposite answers. The circumradius divided by diameter detects this difference. For a larger pattern, the circumsphere condition must hold on every subset. Four Ramsey faces need not make a Ramsey tetrahedron. In the omnific lattice every realizable regular simplex edge length is classified by the parity of the constant term of its square.

[Ramsey patterns on the omnific integers](omnific-integers/monomial-patterns/monomial_patterns.pdf) asks about translations in the additive group, where rotations would change the problem. A monochromatic three-term progression with step $\omega^\alpha-\omega^\beta$ is unavoidable in two colors once five distinct positive exponents are available. For a general integer matrix, the separate test for all set-sized palettes reads the rows after common column shifts and erasure of zeros. A translation can add a site that is absent from the matrix. Dropping this possibility changes the answer. The [finite checks](omnific-integers/monomial-patterns/check_patterns.py) verify the five-site obstruction, a necessary extra column and examples of the graph reduction.

## How to read the SurrealNumbers collection alongside these papers

The [catalogue](SurrealNumbers/docs/manifest.pdf) covers all 69 main texts. Its [notation guide](SurrealNumbers/docs/NOTATION.md) explains changes of convention. The reports share a project and often draw on several manuscripts. The dates of individual folders can reflect copying. Use the questions and hypotheses below to establish the mathematical order.

### When can an infinite series be evaluated?

The [Hahn evaluation paper](SurrealNumbers/docs/surreal/hahn-evaluation-at-omega/README.md) exhibits a square root of $1-x$ in the formal power series ring. Any unital map carrying $x$ to $\omega$ would send that square to the negative number $1-\omega$. Only a finite identity is transported by the map. This argument concerns series with increasing exponents. It leaves the ordinary decreasing-exponent normal forms untouched. For genuinely infinite operations consult the support hypotheses in [surcomplex analysis](SurrealNumbers/docs/surcomplex/README.md).

### Results of the mathematical review

The [paper-by-paper assessment](SurrealNumbers/docs/RESULTS.md) covers all 69 reports. Thirty-six manuscripts have revised statements, proofs or applications. No standalone study lost all its independent content. Common proofs have been consolidated within the relevant papers.

- The [coin calculation](SurrealNumbers/docs/surreal/finite-surreal-probability/article.pdf) reduces every repeated nonreal bias to the peak of a binomial row. The [measure theorem](SurrealNumbers/docs/surreal/hahn-valued-measures-and-probability/article.pdf) treats independent countable alphabets. It assigns different costs to perturbations of common and vanishing letters.
- [Moment inversion](SurrealNumbers/docs/surcomplex/prony-reconstruction-at-surreal-scales/article.pdf) gives separate exact criteria for strict node matching after base extension and for an exact linearized uncertainty region. In the two-node example these begin at different precisions. [Matrix tests](SurrealNumbers/docs/surcomplex/hidden-negative-hermitian-directions/article.pdf) now work on arbitrary well-ordered supports.
- The [transcendence theorem](SurrealNumbers/docs/surreal/transcendence-over-bounded-support/article.pdf) over a bounded-support fraction field works in all characteristics. The [operator paper](SurrealNumbers/docs/surcomplex/infinite-dimensional-hahn-spectral-theory/article.pdf) uses finite Hermitian diagonalization without divisibility and shows that enlarging the exponent group cannot add point spectrum to a normal operator.
- The [field automorphism paper](SurrealNumbers/docs/surcomplex/surcomplex-field-automorphisms/article.pdf) now classifies all valued involutions by their fixed residue fields. Preserving some nontrivial coarsening characterizes fine continuity. Preserving the particular original valuation is strictly stronger.

### Earlier questions and later answers

- [Omnific Diophantine geometry](SurrealNumbers/docs/surreal/omnific-diophantine-geometry/README.md), §21, leads to [polynomial towers](omnific-integers/omnific_towers/README.md). The latter treats affine lifting and distinguishes primitive tuples from tuples generating the unit ideal.
- [Set-sized quotients](SurrealNumbers/docs/surreal/set-sized-quotients-of-omnific-integers/README.md) motivates [refinement](omnific-integers/omnific_refinement/README.md) and [finite intersections](omnific-integers/omnific_intersections/README.md). Compare a quotient recording a constant term with the much finer question of which products generate an intersection of ideals.
- The rank questions in §§34 and 45 of [Omnific groups and lattices](SurrealNumbers/docs/surreal/omnific-groups-and-lattices/README.md) are now compared with the full-group results. [Matrix groups](omnific-integers/omnific_matrix_groups/README.md) addresses the full-group questions. A finite-image result for the elementary subgroup and a free quotient of the full special linear group have different domains. [Shear lengths](omnific-integers/omnific_lengths/README.md) obtains countable images detecting specified subgroups. This does not assert residual countability of the entire group.
- The [surcomplex automorphism paper](SurrealNumbers/docs/surcomplex/surcomplex-field-automorphisms/README.md), §39, treats involutions preserving the valuation. The construction in §10 of [Common multiples](omnific-integers/omnific_intersections/README.md) leaves that class. Compare also [omnific-preserving automorphisms](SurrealNumbers/docs/surreal/omnific-preserving-automorphisms/README.md).
- Start with [trigonometry](SurrealNumbers/docs/surcomplex/trigonometry/README.md), [three-space](SurrealNumbers/docs/surreal/euclidean-three-space/README.md) and [self-embeddings](SurrealNumbers/docs/surreal/surreal-self-embeddings/README.md) for geometric and field operations. The [distance-graph papers](distance-geometry/README.md) ask what survives after most distance information is removed.

### What has a Lean counterpart?

The supplied [formalization ledger](SurrealNumbers/docs/FORMALIZATION.md) indexes 63 of the 69 main reports and maps individual claims to modules. An entry may concern just a special case. The [Lean guide](SurrealNumbers/Surreal/README.md) points to the standard part, the omnific constant term and the example of an infinitesimally flat triangle. The additional coloring arguments in the three Ramsey papers are written proofs. Neither the ledger nor the axiom audit certifies those arguments.
