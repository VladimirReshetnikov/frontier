# A narrow external assumption for the tetrahedron problem

The driver replays **T57 Lemma 5.2** from *Cyclic edge cones for tetrahedral enclosure*. It proves the narrow-box reserve used in Theorem 5.3 conditional on that check. The [analytic bound below six](../GAP-STARS.md) is independent of this calculation.

[Lean project](../README.md) · [T57 source](../../tetrahedral_cyclic_cones/tetrahedral_cyclic_cones.tex) · [T58 guide](../../tetrahedral_john_duality/README.md)

## Reproduce the check

After building the [Lean project](../README.md), run the following commands from this directory. The scripts need only Python 3.10+ and the standard library.

~~~powershell
python -I -B check.py --pure
python -I -B check.py
python -I -B test_check.py
~~~

For a different checkout, append `--lean-project PATH` pointing to the Lake project. If it has never been built, run `lake build` in that project first. The benchmark data are from the 32-fractional-bit paper, but the separate partition calculation here uses grid denominator 1024. Neither command downloads a new Mathlib cache.

- [Partition104.lean](../EnclosingTetrahedron/Partition104.lean) defines the exact claim and proves the implication to the reserve assuming the claim. This file declares no custom axiom.
- [partition104.py](partition104.py) enumerates the 65 partitions and checks two covers by recursive subdivision with unbounded integers. The stack is consumed as it runs. No file of leaves is needed.
- [check.py](check.py) pins both source texts, runs a fresh check, requires the exact per-sign report and a successful exit, and submits a temporary, auditable Lean file. It compares the axiom sets of two pure results and one optional result with explicit allowlists. No generated axiom is saved in the project.
- [test_check.py](test_check.py) exercises the rejection of changed source bytes, truncated or unexpected output and additional axioms. It also checks all 65 canonical labels.

## What is trusted

In the optional run the driver also checks the source hashes of `MixedVolume.lean` and `Normalization.lean`, since the vertex order and volume normalization come from these modules. The build must correspond to the checked sources. Use a clean, pinned checkout for independent reproduction. Precompiled Lean dependencies and the local build environment are trusted as usual.

The optional command adds a single declaration in the namespace `EnclosingTetrahedron.T57.External` after the external program succeeds.

~~~lean
axiom partition104_replay : Partition104
~~~

The statement `Partition104` quantifies over **real** shapes. In the notation of §5 of the paper, for every admissible ordered positive definite shape matrix with determinant $\delta$ and every canonical partition with relative determinant $D$, it asserts

$$
5\delta \le |D| \quad\Longrightarrow\quad
104\delta \le 73+9(2(1-u)+x+y+3|z|).
$$

In particular the trust includes the interpretation of the integer boxes as a proof about real inputs, the polynomial expansion, all domain tests, coverage, arithmetic and the correspondence with the Lean definitions. The program, interpreter and execution environment are part of that trust. A hash detects changes to the reviewed source. An exit code and a leaf count cannot prove the mathematics. Review the small driver itself along with its pinned inputs.

The driver uses a fixed Lean declaration, never prover text from the external program. An untrusted input cannot supply its own proposition. Only the temporary theorem `External.narrow_box_reserve` uses this extra declaration. Lean proves the implication from the partition bound to the strict $103.2\delta$ reserve for $\delta>7/10$ and a supplied loss of at most $63/16384$. The axiom audit is independent of the external calculation. The pure statements with hypotheses still need proofs of those hypotheses before they yield unconditional volume bounds.

## Why the integer check works

1. Write $d=1-u$. Use the nonnegative variables $(1,d,v,x,y,|z|)$ and split on the sign of $z$. The domain for the last five coordinates is $[0,1]^2\times[0,2]^3$. A split replaces a closed box by two closed children covering it.
2. The vertices `vertP` in T09 are twice the vertices in T57. Hence $p_{ij}=(V_j-V_i)^t M V_j/4$ for the Lean vertices $V_i$. Twice each $p_{ij}$ has integer coefficients. Express each group sum in the basis $n_1,n_2,n_3$ by subtracting its $n_0$ coefficient. Expanding three doubled rows gives **eight times** the relative determinant. Canonical labels name blocks in order of first appearance.
3. Discard boxes inconsistent with diagonal ordering or a positive principal minor. The diagonal product $1-3d^2+2d^3-(1+2d)v^2$ is nonincreasing in both variables on the box. Bound the other terms of the determinant by interval endpoints. Discard a box if its upper determinant already proves the conclusion.
4. Any remaining counterexample has $\delta$ larger than the cost divided by 104. Use the greater of the determinant lower bound and the floor of the scaled lower cost divided by 104. Each cubic monomial is nonnegative and bounded using its endpoint values. If every scaled absolute cubic is strictly below 40 times the lower bound, the hypothesis $5\delta\le|D|$ fails for every partition. Otherwise bisect the widest side. A box too small to split is an error, never an accepted leaf.
5. The replay gives 5,866 leaves at depth at most 28 for the positive sign and 12,570 at depth at most 36 for the negative sign. These agree with the paper's `verification/partitions_104.cpp`. The Python implementation expands using the vertex matrix and permutation determinant formula.

## Route to a full enclosure bound

The existing `exists_normalized_body` theorem yields the volume ratio $27/r$ for $r=|K'|/(8/3)$. The T55 and T57 papers scale the reference tetrahedron down by two in each coordinate, so their denominator is $1/3$. The ratio $r$ is invariant under this change. The [pure theorems](../EnclosingTetrahedron/ConditionalBounds.lean) `six_of_normalized` and `t57_of_normalized` check this last division with their exact lower-bound premises.

T55 §§12–13 and 17–19 give a separate route to six. The geometric argument needs a normalized shape with $\delta=s^3$, $s>0$, $\lambda>0$, $\lambda s\ge1$ and $r\ge\lambda F$. With tied column minima only some assignment needs to give this last inequality. The numerical exclusion must cover all potentially minimizing assignments. T55 reports $8F^3\ge729\delta$ from a first pass with 65,555 leaves at depth at most 36. The theorem `first_pass_scale` proves the implication from these scalar hypotheses to $r\ge9/2$. The optional driver does not replay that pass.

The second pass has 19,082,485 leaves at depth at most 74. The 32-bit traversal supplies the rounded threshold $22119081575/2^{32}$. T56 and T57 reuse the actual coverage and precision data to transfer additional margins. For T57 the final threshold is $22119081752/2^{32}$. A replay of only the six checks in T57's `verification/run_checks.sh` omits the inherited traversal. The present demonstration replays only the independent calculation for 65 partitions with coefficient 104. It does not certify the other numerical lemmas, coverage of the inherited shape tree, the margins at every kind of leaf, or the reduction from a convex body to those inequalities.

[T58](../../tetrahedral_john_duality/README.md) uses a different partition inequality with coefficient 140, an additional central-region check and an exterior estimate. None is implied by the coefficient-104 replay.
