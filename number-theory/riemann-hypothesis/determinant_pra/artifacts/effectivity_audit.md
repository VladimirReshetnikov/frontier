# Effectivity audit: CM jets, seesaw, Galois representations, Selmer groups

Repository: `VladimirReshetnikov/RH`, commit `161683ec208cf08df64e35d3e159e0d74dd7407f`.

This is a mathematical/source audit, not a new iPRA derivation. No reference or PRA project was built by this audit. Source locations below are relative to `grh/Lean/grh/src/`; exact signatures and immutable GitHub links are in `source_signatures.md`. The graph JSON/CSV records 25 principal boundary nodes and 11 supplementary finite-encoding nodes. It is a curated boundary graph, not a claim to have extracted every declaration dependency from Lean proof terms.

## 1. Result and scope of the obstruction

The reference gives several finite consequences that are promising targets for iPRA, but it does not supply a complete primitive recursive construction of the finite data consumed by the determinant argument. The difficult obligations are not the ordinary determinant arithmetic. They are the production and identification of the correct finite coefficient, Galois, local-condition and auxiliary-prime data.

There is a concrete obstruction to one tempting shortcut: a finite list of integral coefficients in `C_p`, a requested precision, and its length do **not** bound the degree of a local field in which representatives exist. The generic finite-residue existence theorem in `FiniteNormalizedJetResidue.lean` cannot be strengthened to a degree bound depending only on those three parameters. Section 3 proves this with one coefficient and precision `p`.

This does not show that the normalized CM coefficients actually used in the main inequality have unbounded degree in their natural parameters. Some supplementary source files already give degree bounds for those specialized coefficients. Nor does it show that the desired scalar inequality is unprovable in PRA. It identifies an invalid generic replacement and the additional input that an honest replacement must contain.

The shortest local route is consequently conditional on a **marked finite coefficient packet**: the packet must represent the original source coefficients and operators, not merely arbitrary coefficients satisfying an unrelated collection of finite identities. Given that packet, the subsequent coefficient truncation, residue encoding, finite linear algebra, determinant and kernel-count statements are finite arithmetic.

## 2. Main source boundaries and exactly what their finite consequences must say

### 2.1 Seesaw: an exact finite matrix identity with a marked scalar

`New/UpperBound/Seesaw/IntegralAsCosetSum.lean:367`, `New.Grading.exists_integral_eq_sum_over_cut`, reduces an integral to a finite weighted coset sum. Its proof at lines 387–391 chooses a measurable cutoff for a proper action and defines a complex scalar by integration. It does not return rational approximation rates or algebraic data for that scalar.

`New/UpperBound/Seesaw/SeesawIdentity.lean:624`, `seesaw_identity`, states:

\[
 \exists c\in\mathbf C^\times\;\forall\vartheta\;\exists\Psi\text{ finitely supported},\quad
 \operatorname{ChainDatum}(\vartheta,\Psi)\land
 \forall\varphi\;
 L_\vartheta(P_{g,t}\varphi)=c\,U_{\vartheta,\Psi}\varphi.
\]

The support, integrality and size conditions on `Psi` matter; replacing the identity by an unrestricted matrix factorization discards the estimates needed later. For a selected finite source basis and finite list of twists, the required consequence is a finite list of exact matrix equalities with the same scalar `c`, along with the listed support and integrality conditions. It is enough to check those equalities on the selected spanning columns once their spanning property is proved.

Two honest routes are possible:

1. Construct an algebraic packet for all involved entries and the scalar, then check exact identities in a coded number field.
2. Eliminate the scalar algebraically in the determinant ratios and prove all remaining identities directly on finite matrices.

An approximate seesaw identity is another possible research route only after its matrix-error contribution is explicitly charged to the final slack. The reference equality is exact; replacing it by unbudgeted numerical agreement would be invalid.

### 2.2 Formal groups: only finite jets are consumed, but their provenance matters

`Lib/CM/FormalGroup/FormalParameter.lean:224`, `exists_scaled_formalParam`, produces a parameter `varpi` and an integral power series `Y` with

\[
 |\varpi|_p=p^{-\rho_p},\qquad T(\varpi z)=\varpi Y(z),\qquad
 Y-Y^{q_p}\equiv z\pmod {\pi_p}.
\]

Its final coefficient assertion gives the coefficients of `Y` modulo `pi_p` as those of `sum_j z^(q_p^j)`. Through degree `<J`, this is a finite coefficient congruence.

`New/Derivatives/FormalGroup/FrobeniusCongruence.lean:257` gives

\[
 q_p g(z)-g(\pi_p z)=\pi_p H(z),\qquad H\in\mathcal O[[y]].
\]

Below degree `J`, this becomes `q_p g_n-pi_p^n g_n=pi_p H_n` for `n<J`. Denominators must be cleared before reducing modulo a prime power. The auxiliary coordinates in the integral series ring must also be related to the original source parameter.

`New/Derivatives/Vacuum/Divisibility.lean:201` gives a non-split normal form for the actual normalized theta jet. Its definition is in `New/Derivatives/Divisibility/NormalForm.lean:49`. Schematically,

\[
 F(\varpi z)=W(z)\exp\left(\frac{\varpi^{p+1}}p
   \sum_{e\in S}\sum_{j\ge0}\ell_{e,j}\Gamma_e(z)^{p^j}\right).
\]

Here `Gamma_e` has total degree `p^e+1`; therefore only pairs satisfying `(p^e+1)p^j<J` can contribute below total degree `J`. This immediately gives finite bounds on the indices required in a truncated identity. It does not supply bounds on the fields containing its coefficients.

`norm_jet_minorProd_jetSeries_le` at line 232 then uses the normal form only to bound a finite minor-product derivative. That derivative can be computed from a sufficiently large finite jet. A legitimate replacement is a finite divisibility certificate for precisely that derivative, with a precision budget greater than the demanded valuation threshold after all denominator scalings have been included.

The supplementary `FiniteJetRecurrence.lean:25,38,48,62,70` gives the following finite recurrences. Writing `X_n,Y_n,g_n,theta_n` for coefficients and using the source constants `a1,g2`,

\[
\begin{aligned}
 X_0=Y_0=g_0=g_1&=0,&\theta_0&=1,\\
 (n+1)X_{n+1}&=2Y_n+a_1X_n,\\
 (n+1)Y_{n+1}&=[n=0]+3\sum_{i+j=n}X_iX_j-a_1Y_n,\\
 (n+2)(n+1)g_{n+2}&=2g_2[n=0]+X_n,\\
 (n+1)\theta_{n+1}&=-\sum_{a+b=n}\theta_a(b+1)g_{b+1}.
\end{aligned}
\]

These recurrences are finite arithmetic after denominator clearing. The remaining obligation is a bounded field packet for the initial coefficients and a proof that these finite recurrences compute the normalized source jet.

### 2.3 Galois attachment: the missing finite theorem is tied to actual Hecke data

`Lib/GaloisRep/Main/OddRank.lean:418`, `New.GaloisRep.sphericalCompat_of_odd`, constructs representations over quadratic steps indexed by every natural `T`, then glues representations of open subgroups. Lines 422–425 describe the construction, and the proof calls `exists_attached_of_open_subgroups` at line 494. No effective stage or finite quotient-size bound is returned.

`Lib/GaloisRep/Main/AllRanks.lean:465`, `sphericalCompat_std`, obtains attached representations for all ranks and uses density of `mostFrobenii` to cancel extra character summands. `New/Congruences/GaloisRepresentations/RowsFromEigensystems.lean:480`, `exists_isMainSummand_descentPair`, calls this attachment theorem at lines 521–522. Another theorem in that file, `exists_isMainSummand_of_isRepOfType` at line 391, uses a limit of Hecke traces and uniqueness of limits at line 429.

The finite statement needed downstream is stronger than “there exist matrices defining a representation of some finite group.” It must say that, for the finite Hecke algebra and selected eigensystems actually used, there are:

- a bounded coefficient ring;
- a bounded finite Galois quotient with certified number-field arithmetic;
- representation or pseudorepresentation tables satisfying the group laws;
- Hecke polynomial identities at the required finite Frobenius classes;
- the local conditions that give the subsequent Selmer bounds.

All these tests are finite once presented as tables, but the reference does not furnish a primitive recursive construction or size bound for the tables at this boundary. In particular, a bound on the dimension of the space of forms does not bound the field of coefficients of an arbitrary presentation without an effective Hecke algebra construction.

### 2.4 Selmer groups: finite coefficient precision is enough for the final length bound

`New/Congruences/Selmer/Line.lean:86`, `length_selmerModule_divisibleQuot_le`, already isolates a useful finite-level fact. If the Selmer module with coefficients `O/a` has length `<v_O(a)`, then the divisible-coefficient module is no longer than that finite-coefficient module.

Let `O` be a DVR, `pi` a uniformizer, residue field cardinality `p^f`, and `v_p(p)=1`. Let its ramification index be `e`, so normalized length is ordinary `O`-length divided by `e`. For a rational target `b=A/B`, with `A>=0` and `B>0`, choose

\[
 a_0=1+\lfloor eA/B\rfloor.
\]

A finite Selmer module `K` over `O/pi^(a_0)` satisfying

\[
 |K|^B\le p^{feA}
\]

has `length_O(K)<=eA/B<a_0`. The cited source theorem then bounds the divisible-coefficient group by the same target. One can instead take `O/p^M` for an integer `M>b`; its size is `p^(efM)`.

This is useful because the final conclusion is a finite count, not a statement about an infinite divisible module. It remains essential to identify the counted kernel with the correct Selmer module. The source uses cocycles vanishing at a selected element `gamma`, so that representatives of cohomology classes are controlled; one should not silently replace this with an unrelated raw cocycle count.

For a finite ring of size `Q` and a matrix with `k` columns, define

\[
 \operatorname{KerCount}(A)=
 \sum_{x<Q^k}[\forall i<\operatorname{rows}(A),\;(Ax)_i=0].
\]

Then the desired finite length assertion is the bounded natural-number formula

\[
 \operatorname{KerCount}(A)^B\le p^{feA}.
\]

This formula is primitive recursive. Its usefulness depends on proving that `A` contains all relevant local and global conditions, or proving that its kernel is a larger module whose same upper bound suffices.

`OneSystem.lean:407` yields a matrix with finitely many columns and possibly infinitely many rows. The supplementary `SelmerReducedSystem.lean:25` replaces the rows by the set of distinct reduced rows, at most `Q^k` of them. This does not supply a bound on the witnesses showing which row vectors actually occur. A row-cardinality bound and an algorithm for finding the complete row set are different statements.

The deepest local row obligation is visible in `LocalLoss/Basic.lean:511–519`: `crysRelations` is the union of all linear relations satisfied by crystalline cocycles on decomposition groups. `LocalLoss/CrystallineCocycles.lean:571` bounds a dual defect using crystalline lattices, completion groups and Kummer charts. Its finite replacement must include complete local relation matrices, or a certified larger kernel with the required cardinal bound. Merely asserting a rank cap on a matrix one has chosen is insufficient.

### 2.5 Auxiliary primes and the final regular family

`Selmer/AuxiliaryPrimes.lean:317`, `New.Selmer.exists_isAuxPrimeDataAt`, chooses S-unit generators, roots and a corresponding open subgroup, then applies qualitative Chebotarev at line 362. Its output prime has no displayed norm bound. A finite replacement needs a coded extension, a finite Frobenius conjugacy class, an explicit prime bound and a checkable ray-class character certificate. An effective Chebotarev estimate alone is not enough unless the discriminant and degree of the particular extension have also been bounded and the estimate has been internalized to the required arithmetic theory.

`Selmer/Line.lean:646` produces `s0` and an eventual-in-`N` supply of twist polynomials. The arithmetic part is easy once its witnesses are fixed: the proof sets `s0=2*c*(1+s)` at line 675 and requires only `N>M`, `M<=Nr`, and `Mprime<=Nr` at lines 676–682. Thus

\[
 N\ge\max\{M+1,\lceil M/r\rceil,\lceil M'/r\rceil,H\}
\]

is sufficient for that last stage. The unresolved parameters are `s`, the descent and coefficient data, and the auxiliary primes; writing the explicit maximum does not bound those earlier witnesses.

`FitTwistsExist.lean:475` chooses main summands for a finite set of Hecke eigensystems that are themselves functions on infinitely many places. At line 517 it produces a regular family

\[
 \theta:\{(p,\iota):p\text{ prime},\;\iota:\mathbf C\cong\overline{\mathbf Q}_p\}\to\text{twists}
\]

by choice. `OneLift/LiftVolumeHeight.lean:603` combines the resulting estimates across all complex automorphisms and all such p-adic isomorphisms.

A fixed algebraic scalar in a known number field has finitely many conjugates and finitely supported nonzero valuations. This fact does not by itself bound the family-dependent values obtained from `theta(p,iota)`: the scalar and the twist vary with the prime. A finite replacement must either prove all required omitted-prime estimates, with an explicit tail when needed, or bypass this global family by a fixed-scalar finite product-formula certificate. The core report treats the subsequent algebraicity/height obstruction.

## 3. A rigorous obstruction to a generic local-field degree bound

Consider the supplementary theorem `New/Derivatives/FormalGroup/FiniteNormalizedJetResidue.lean:22`:

> Every finite tuple `x : I -> O_Cp` has representatives modulo `p^h` in the integers of some finite extension `L/Q_p`.

At lines 33–36 it uses density of `Qpbar` in its completion to choose approximations. At line 46 it adjoins their finite range. The proof returns no degree bound.

**Proposition.** There is no function `B(p,h,m)` such that every `m`-tuple in `O_Cp` has simultaneous representatives modulo `p^h` in a finite `L/Q_p` of degree at most `B(p,h,m)`, even when `p=2`, `h=1` and `m=1` are fixed.

**Proof.** Use normalized valuation `nu(2)=1`, so congruence modulo `2` means `nu(x-a)>=1`. Choose

\[
 d>B(2,1,1).
\]

Let `K_d/Q_2` be an unramified extension of degree `d`. Its residue field is `F_(2^d)`. Choose an element `alpha` which generates this field over `F_2`, and let `x=[alpha]` be its Teichmueller lift in `O_(K_d)`.

Suppose an integral `a` in a finite extension `L/Q_2`, viewed inside the same algebraic closure and completion, satisfies `nu(x-a)>=1`. Since this valuation is strictly positive, `x` and `a` have the same residue. The residue of `a` therefore contains the field `F_2(alpha)=F_(2^d)`. If the residue degree of `L` is `f`, then

\[
 \mathbf F_{2^d}\subseteq\mathbf F_{2^f},\qquad d\mid f,
 \qquad[L:\mathbf Q_2]=e f\ge d.
\]

This contradicts the proposed bound. The density proof actually obtains a strict approximation `nu(x-a)>h`; that stronger precision does not avoid the argument. The same obstruction works for every positive precision and every nonempty tuple length. QED.

The missing parameter is the complexity of the coefficients. A bound `Binput` on the degree of an actual coefficient field suffices; a length and a precision alone do not.

The specialized supplementary theorems give reasons for optimism, but are not complete certificates:

- `Lib/CM/FiniteCurveJetLocalField.lean:57`: curve jet coefficients lie in a local field of degree at most `24*h`, where `h` is the quadratic class number.
- `Lib/CM/FiniteTorsionJetField.lean:64`: a finite shifted theta jet lies in a local field of degree at most `24*h*(2*N^2)^2`.

These assertions bound degrees but do not return defining polynomials, coefficient algorithms, integral bases or height bounds. They also do not automatically cover every auxiliary normal-form witness. The next section explains how linear descent can avoid having to bound such witnesses separately once the original coefficients are in a known field.

## 4. An explicit natural-number finite jet certificate

This section gives a completely finite certificate format. It does not assert that the correct packet for the original analytic source has been constructed.

Let `p` be prime, `h>=1`, `q=p^h`, and `1<=d<=B`. An element of the additive group `(Z/q)^d` is coded by a number `<q^d`. Its `i`th digit is

\[
 \operatorname{dig}_q(x,i)=\left\lfloor x/q^i\right\rfloor\bmod q.
\]

Code a multiplication table by `c<q^(d^3)` with entries `c_(ijk)` read from its digits. Define

\[
 (x\star_c y)_k=\left(\sum_{i,j<d}x_i y_j c_{ijk}\right)\bmod q.
\]

The resulting vector is recoded in base `q`. A unit vector `u<q^d` and the basis equations for commutativity, associativity and `u*e_i=e_i` define a bounded formula `Ring(q,d,c,u)`. Distributivity follows from the bilinear definition. One may add a finite uniformizer/residue-field certificate when valuation tests are required; ring axioms alone do not identify a DVR quotient.

Let a packet `T` specify positive natural dimensions `a,b`, a matrix `C` of `a*b` elements and a target vector `v` of `a` elements, all in this ring. It also specifies which finite jet equations these are. A conservative coefficient-cut size is `a<=J^s` for `s` source variables and `b<=J^r` for `r` auxiliary variables, because every exponent in a monomial of total degree `<J` is individually `<J`.

The bounded natural formula is

\[
\begin{split}
 F(T,p,J,h,B)\;:\Longleftrightarrow\;&p\text{ prime}\land h,J\ge1\land1\le d\le B\\
 &\land c<q^{d^3}\land u<q^d\land\operatorname{Ring}(q,d,c,u)\\
 &\land\operatorname{DimensionsAndEntryBounds}(T,J,q,d)\\
 &\land\exists G<q^{db}\;\forall i<a,\quad
   \sum_{j<b} C_{ij}\star_c G_j=v_i.
\end{split}
\]

All equalities here are equalities of the base-`q` vector codes, and every quantifier is bounded. The dimensions/entry-bound formula simply checks the displayed finite list lengths, each entry `<q^d`, and the stated `J`-bounds; it does not certify provenance from a CM object. The least `G` in this bounded search is primitive recursive.

For a specified finite extension `L/Q_p` of degree `d`, `O_L` is free of rank `d` over `Z_p`. Therefore `O_L/p^h` has exactly the displayed additive coding and the multiplication table has size `<q^(d^3)`. A list of `m` residues has code `<q^(dm)`. `FiniteJetResidueTableCode.lean:43` and `SelmerResidueWords.lean:24` implement bounds of these forms in ordinary Lean.

The supplementary `FiniteJetLinearDescent.lean:69` provides another useful theorem. If a finite system `C*G=v` has coefficients and right-hand side in `O_L`, and has an integral solution after the local inclusion `O_L -> O_Cp`, it has a solution in `O_L`. The proof uses faithful flatness of the local inclusion of valuation domains. At a finite level, this can be replaced by a Smith-form or elementary divisor calculation over an explicitly presented DVR. Thus no extra extension for `G` is required **provided the actual `C` and the actual source jet `v` have already been identified in `O_L`**.

Precision must be stated with the valuation convention:

- If `x,y` are integral, `y!=0`, and `nu(y)<=h`, then `y|x` in `O_L` is equivalent to solvability of `y*z=x` in `O_L/p^h`, because `p^h O_L` is contained in `y O_L`.
- To certify an upper bound `nu(x)<=b` from residues, take `h>b`. Precision equal to the threshold can erase a witness of equality.
- If all entries of two integral matrices agree modulo `p^h`, their determinants agree modulo `p^h`.
- If an `r` by `r` matrix is made integral by multiplication by `p^a`, its determinant is scaled by `p^(ar)`. A nonvanishing/upper-valuation target `b` therefore calls for `h>b+ar` after this scaling.

The unresolved lemma is not the bounded search in `F`. It is a bounded, source-correct construction of `T`, together with the proof that its finite equations and finite output represent the exact normalized source derivative needed by the determinant estimate. Replacing that construction by an arbitrary `T` would repeat the known `terminalComparisons` pitfall: arbitrary terms have no unstated geometric structure.

## 5. An explicit replacement for the harmonic existential

The source `Selmer/RootsOfUnity.lean:97` invokes divergence of the harmonic series to choose an exponent. This use is elementary and can be removed completely.

For rational `rho>0`, `delta>0`, and `B>=0`, set

\[
 L=1+\lceil1/\rho\rceil,\qquad
 t=1+\left\lfloor\frac{2B}{\delta}\right\rfloor,\qquad
 H=L\,2^t.
\]

For prime `p` and `h>=L`,

\[
 \phi(p^h)=(p-1)p^{h-1}\ge2^{h-1}\ge h,
 \qquad\frac1{\phi(p^h)}\le\frac1h<\rho.
\]

Every `h` in `[L,H)` therefore belongs to the source set `radiusExponents p rho H`. Partition that interval into the `t` dyadic blocks

\[
 L2^i\le h<L2^{i+1}\quad(0\le i<t).
\]

Each block has `L2^i` terms, each at least `1/(L2^(i+1))`, so its contribution to `sum 1/(h+1)` is at least `1/2`. Consequently

\[
 \delta\sum_{h\in\operatorname{radiusExponents}(p,\rho,H)}\frac1{h+1}
 \ge\frac{\delta t}{2}>B.
\]

This is exactly the strict inequality required by the source theorem. It uses only finite rational arithmetic and elementary induction.

For `exists_rootsOfUnity_ellVal_eval_le_add` at line 474, take

\[
 \delta=\frac{\min\{\varepsilon,1\}}{s_0+2},\qquad B=\beta+1
\]

and use the same `H`. This is uniform in the degrees of the polynomials, as is the source theorem. The cost of evaluating the input polynomials still depends on their finite input size. For the wrapper handling powers `1<=j<=m`, `GeneralTheorem.lean:325`, use `rho=r/m` and `beta=m sum_i beta_i` before this substitution.

All required roots lie in one extension obtained by adjoining a primitive `p^H`-th root of unity. Its degree over a **known coefficient field** is at most `phi(p^H)<=p^H`; one does not need a separate extension per coordinate. A tuple of at most `s0` root choices has a search bound `(p^H)^s0`. If the coefficient field has absolute local degree `d0`, the enlarged absolute degree is at most `d0*p^H`; a relative cyclotomic degree alone does not bound its residue cardinality.

This resolves only the harmonic exponent. The size `s0`, the actual coefficient packet, complete Selmer rows and bounded auxiliary primes remain separate problems.

## 6. A conditional explicit bound for finite cocycle quotients

The generic topological finiteness proof in `OneSystem.lean` can be replaced at the finite coefficient stage by an enormous explicit bound **if a marked coefficient ring, representation and ramification set are supplied**. The following is a paper-level lemma; it is not claimed as an existing PRA proof or as a bound on the missing attached representation.

### 6.1 Statement

Let `E/Q` have degree `d_E`. Let `R` be a finite commutative ring of cardinality `Q`, and let

\[
 \rho:G_E\to\operatorname{GL}_r(R),\qquad c:G_E\to R^r
\]

be continuous, with `c(gh)=c(g)+rho(g)c(h)`. Assume both are trivial on inertia outside rational primes `<=P`, and assume every prime ramifying in `E/Q` is also `<=P`. Define

\[
\begin{aligned}
 D&=d_E Q^{r+r^2},\\
 \Delta&=(P!)^{D(D+1)},\\
 R_0&=2^D D^6(\Delta+1)^2,\\
 H_0&=2^D(1+R_0)^D,\\
 N_0&=D(2H_0+1)^D.
\end{aligned}
\]

Then `rho` and `c` factor through a Galois extension `L/E` with `[L:Q]<=D`, ramified only at rational primes `<=P`, discriminant absolute value at most `Delta`, and a monic defining polynomial over `Z` of degree `<=D` whose coefficients have absolute value `<=H0`.

Moreover, in a fixed algebraic closure, every such field `L` is contained in the compositum of the splitting fields of all monic integer polynomials of degree `<=D` and coefficient bound `H0`. There are at most `N0` polynomials, and this common compositum has degree at most

\[
 (D!)^{N_0}.
\]

This supplies a bound for a common quotient of all such finite-coefficient cocycles. It is much too large for practical computation; its purpose is to expose a primitive recursive bound where the source only states finiteness.

### 6.2 Proof and all size steps

The affine map

\[
 g\longmapsto(c(g),\rho(g))\in R^r\rtimes\operatorname{GL}_r(R)
\]

is a continuous homomorphism. Its image has size at most

\[
 Q^r\,|\operatorname{GL}_r(R)|\le Q^r Q^{r^2}.
\]

Its kernel is open and normal, so the fixed field is finite Galois over `E`; this proves the degree bound. No assumption that `R` is a field is needed, since invertible matrices form a subset of all `r` by `r` matrices. Triviality of both `rho` and `c` on inertia gives the ramification bound for `L/E`. The hypothesis on `disc(E)` is needed to transfer it to `L/Q`.

For completeness, the crude discriminant bound follows from the elementary local different estimate. For a local extension of ramification index `e`, choose a uniformizer after passing to the maximal unramified subextension. Its monic Eisenstein polynomial is `f(X)` of degree `e`, and the different exponent is `v(f'(pi))`. The derivative terms have distinct valuations modulo `e`, so the minimum is attained uniquely. In particular it is at most the valuation of the leading derivative term:

\[
 d_{\mathrm{loc}}\le e-1+e\,v_p(e).
\]

For a global degree `n<=D`, summing `f_i d_i` over places over `p` gives

\[
 v_p(\operatorname{disc}L)
 \le\sum_i e_i f_i(1+\log_p e_i)
 \le n(1+\log_p n)\le D(D+1).
\]

Thus `|disc L|<=prod_(p<=P) p^(D(D+1))<=(P!)^(D(D+1))`.

Here is a detailed generous polynomial-height bound. Embed `O_L` in its Minkowski space and use the symmetric convex body defined by `|sigma(x)|<=1` for every real and complex embedding. Its volume is `2^r1*pi^r2`, while the lattice covolume is `2^(-r2)*sqrt(|disc L|)`. Minkowski's second theorem therefore bounds the product of successive minima by

\[
 (2/\pi)^{r_2}\sqrt{|\operatorname{disc}L|}\le\sqrt\Delta.
\]

Every successive minimum is at least `1`: a nonzero algebraic integer all of whose conjugates have absolute value `<1` would have a nonzero integer norm of absolute value `<1`. It follows that the largest successive minimum is at most `sqrt Delta`. With a harmless factor `2`, choose a rational basis `b1,...,bn` of integral elements with all conjugates bounded by `2 sqrt Delta`.

For each pair of distinct embeddings `(sigma,tau)`, the equality

\[
 \sigma\Bigl(\sum_i t_i b_i\Bigr)=\tau\Bigl(\sum_i t_i b_i\Bigr)
\]

is a nonzero linear condition on `(t_i)`. Let `M=max(1,n(n-1)/2)`. Each such condition excludes at most `(M+1)^(n-1)` points of the grid `{0,...,M}^n`; there are at most `n(n-1)/2<M+1` conditions. Some grid point avoids them all. The resulting integral `alpha=sum t_i b_i` has distinct values under all embeddings, hence generates `L/Q`. Every conjugate is bounded by `2nM sqrt Delta`, which is at most the deliberately oversized `R0` above, including the case `n=1`.

The minimal polynomial of `alpha` is monic over `Z`; each coefficient is an elementary symmetric sum of its conjugates, so its absolute value is at most `2^D(1+R0)^D=H0`. The number of candidate polynomials is at most

\[
 \sum_{n=1}^D(2H_0+1)^n\le D(2H_0+1)^D=N_0.
\]

Every degree-`n` polynomial has splitting field degree at most `n!<=D!`; degrees multiply under compositum, giving the displayed common-field bound. Each actual subfield is contained in the splitting field of its defining polynomial, so enumerating isomorphism types does not lose conjugate embeddings.

### 6.3 What this does and does not remove

This lemma replaces an unbounded topological assertion about a finite-coefficient cocycle by a quantitative search bound, conditional on finite input data and ramification bounds. It is a statement for the supplied module `R^r`; it does not by itself prove the stronger source interface uniformly over every coefficient extension or every arbitrary `m`-torsion abelian group. A selected-parameter proof may use the weaker finite statement if it proves that only the supplied coefficient modules are consumed.

The finite geometric and algebraic lemmas in its proof would themselves need iPRA implementations if this route were used. The proof above does not establish that the Galois representation attached to the given automorphic eigensystem has a coefficient ring of a bounded size, nor does it supply complete crystalline relations. It does not bound the auxiliary Chebotarev prime until the specific extension and all extra root/unit data are put into a marked bounded packet.

## 7. Reduced open list and estimated implementation scale

The audited class-(iii) nodes can be grouped into the following specific finite obligations. These are obligations to prove, not new axioms and not claims that all have known primitive recursive bounds.

| Obligation | Finite statement needed | Scale estimate |
|---|---|---|
| Marked CM and seesaw coefficients | Construct bounded fields/bases/residue tables for the actual normalized jets and matrices; prove the exact selected identities and support bounds. | Large: approximately 10–30 substantial modules once a coherent finite algebraic-number and local-field library exists. |
| Effective finite Hecke and Galois attachment | A bounded Hecke algebra/eigensystem presentation and finite Galois tables attached to it, with the required local compatibility. | Very large; no honest short module estimate follows from the source. This is a principal unresolved theorem, not a routine encoding task. |
| Finite crystalline local models | Bounded complete local relation matrices, with the source dual-defect/count inequalities. | Very large; another principal unresolved theorem. The source's finite numerical loss formulas do not themselves produce the local matrices. |
| Bounded global Selmer and auxiliary-prime data | Common cocycle quotient, complete global rows, bounded prime and character certificates, including all ramification and field bounds. | Large after finite attachment/local packets; the conditional quotient bound removes one qualitative finiteness step. Effective Chebotarev and source identification remain. |
| Global scalar/family to selected finite comparison | Fixed-scalar algebraic product-formula certificate, or a sufficient finite family plus all omitted-prime estimates, then the exact PRA comparison interface. | Medium for finite arithmetic; large/unresolved for the marked scalar and sufficiency proof. |

The estimates describe mathematical implementation families, not measured Lean line counts. They should not be read as a schedule. The explicit harmonic bound and finite count/encoding formulas are much smaller: a few elementary arithmetic lemmas plus existing coding infrastructure. They are useful progress because they prevent these easy existential choices from being mistaken for the central obstacle.

All eleven supplementary files audited here are **outside** the 794-file local import closure of `New.Reduction.MainInequality`. Their presence shows possible bridges; it does not show that the main proof already consumes them, and it does not make them iPRA derivations.

The specific deliverable of this audit is therefore option (b), an identified present obstruction, together with conditional finite replacements at several interfaces. The generic local-residue degree bound is provably false without coefficient-complexity data. The finite Hecke/Galois attachment, complete crystalline relation system and marked global scalar/family reduction are not supplied in a finitary bounded form by the audited reference. Nothing here establishes that another proof of the selected scalar inequality cannot avoid these reference constructions.
