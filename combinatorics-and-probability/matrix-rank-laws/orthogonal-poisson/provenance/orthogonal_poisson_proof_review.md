> Review provenance: this review was performed by an assistant workstream separate from the proof author. It records the proof-development audit; the lead workstream subsequently read the final manuscript. It is not an external referee report.

# Independent audit of the critical orthogonal-kernel Poisson proof

Audited source: the working proof notes used to prepare `orthogonal_poisson.tex`, together with the actual pinned article's `spn:lem:fibre`, `spn:eq:fibre-bounds`, `spn:eq:overlap`, `spn:eq:comp`, `spn:thm:threshold`, and `spn:q:binary`.

## Verdict

I found no fatal gap. The claimed Poisson law follows from the stated and proved cluster-factorization estimate and the source inputs. The main possible failure modes were checked explicitly below. This is an independent assistant review of a human-readable proof, not external peer review or formal verification. No global literature-priority claim is assessed here.

## Fourier Gram mixing

A character on symmetric binary matrices evaluates on zz^T as a squarefree quadratic polynomial Q(z); the diagonal matrix coefficients become its linear part. Its polar form is alternating. If its rank is rho, some block B_ij has rank at least rho/c^2 because rank of a block matrix is at most the sum of the ranks of its embedded blocks. A principal restriction containing that rectangular submatrix has rank at least rank B_ij, even if i!=j. Agreement of masks places i and j on the same side (x or y) in at least delta rows. Restricting to codimension h loses at most 2h in polar rank, so the displayed exponential bias estimate is valid.

The rank count 4*2^(m rho) is a safe overestimate: choose the image/radical subspace and an alternating form on a rho-dimensional quotient. The 2^m allowance for linear parts is also safe. For h=0, purely linear nonzero characters vanish because the two complementary row spaces together contain every coordinate. For h>=1 their possible survival is included among the low-rank terms. The constants K_c and delta>=16c^2m more than suffice for the high-rank geometric tail.

Wording caution: fixing some rows preserves the conclusion only if the required mask-agreement counts still hold among the remaining random rows. The actual CF proof correctly applies the bounds to its good rows with the adjusted delta; the preliminary generic wording should make this explicit.

## Projection defects

The formula lambda_I(L)=h-dim(L intersect E_I)-dim(L intersect E_Ic) follows from rank P_I|L and P_I L intersect L=L intersect E_I. The subadditivity delta_L(PQ)<=delta_L(P)+delta_L(Q) is valid without invariance assumptions: write QL inside L+W and bound PQL inside PL+PW.

For each fixed block i, one distinguishing mask for every j!=i, oriented to contain i, has product exactly the projection P_i. Averaging the defect inequality over these choices gives the stated bound. Transversality makes delta_L(P_i)=rank P_i|L, and the combined block projections are injective on L. Summing their ranks gives the required entropy lower bound. There is no illegitimate assumption that L is itself a coordinate subspace.

## Relation strata and quotient Gram dimensions

The witness identity counts each ordered basis exactly |GL_ri| times and uses Y_i=QX_i. Any nonzero mapping probability requires common relation space L and equal Gram matrices. The row count 2^{n(m-h)-sum lambda} follows from the two projected annihilator dimensions. Choosing a basis of E/L identifies the mapping event with an ordinary regular frame event in dimension d=m-h, exactly as required by the source orbit lemma.

In CF, A_j=L intersect F_j and A=directsum A_j give a transverse quotient C=L/A in E/A: if a quotient vector lies in F_j/A_j, subtracting its representative in A shows it came from L intersect F_j=A_j. Hence projection-defect lemma D applies to C.

For h>0, the Gram condition is counted in Sym_{m0}, while the mapping probability uses dimension m0-h. This is consistent. The larger-dimensional Gram bound is merely an upper bound with loss factor 2^{K_c m0h}, which covers the forced radical. The favorable factor 2^{D_{m0-h}-D_{m0}} is correctly discarded. Ignoring extra C constraints on bad rows enlarges the set being counted; the mapping-probability bound is applied uniformly to the admissible exact-kernel subset, so no invalid configuration is assigned a positive probability in the actual expectation.

## Rank and all-ones exceptions

For h=0, any fixed nonzero quotient vector v has a nonzero component in one cluster. The central representative ensures at least n/3-B good rows give a nontrivial equation in Xv=0. Conditional Gram mixing with h=1 avoids dividing a crude exceptional probability by the tiny Gram probability. The same argument applies to Y.

If Xv=j_n is consistent, every good row imposes one nontrivial equation, so the n-B cost is correct. For a contributing all-ones stratum, there must be a common quotient vector a with Xa=Ya=j_n. Removing a from a quotient basis produces a regular (d-1)-frame; every orthogonal map fixes j_n, so matching this smaller frame is sufficient and gives the mapping factor 2^{-n(d-1)+D_{d-1}}. Relative to the ordinary d-frame factor this is 2^{n-d}, safely bounded by 2^n.

On a good row the two conditions x_u a=y_u a=1 are either inconsistent or independent conditions on independent row variables, including after C constraints. Thus they cost two bits per good row. The extra affine codimension only changes the Gram allowance by 2^{O_k(m)}; at most 2^m choices of a are also harmless. The resulting factor 2^{-n+2B+O_k(m)} is genuinely negligible since B,m=O_k(sqrt n). This correctly handles the characteristic-two fixed vector rather than importing GL_n heuristics.

## Factorization and rare indicators

All error estimates in the h=0 stratum are uniform in A and in fixed bad-row values. Since quotient dimension m0 is at least r for nonempty clusters, the Gram mixing error tends to zero uniformly. Positive summation over A therefore preserves the relative error. The cross-cluster relation count is at most 4*2^{m0h}, and condition F makes the total h>=1 contribution exponentially smaller uniformly in A.

The conversion from witness counts to event indicators is valid: for b>=r+1,

G(b,r)/G(b,r+1)=(2^{r+1}-1)/(2^{b-r}-1)<=2^{r+1}-1.

At b=r the claimed difference is zero. Telescoping products and the mixed r/r+1 CF estimate give relative O_ell(2^{-r}), as stated. No independence assumption is substituted for a joint estimate.

## Clustered tuples and factorial moments

The scale-selection argument works because component partitions only coarsen. Equality of consecutive component counts therefore means equality of the partitions, which forces all intercluster folded distances above the next scale. There is always such a transition among ell transitions. Folded Hamming distance is a quotient metric; choosing orientations near a representative makes all ordinary within-cluster distances agree with folded ones once the O_ell(r) diameter is below n/4.

One farthest pair per nonsingleton cluster is enough. It controls the true diameter e of that cluster, so every omitted support lies in a folded ball of radius e. Its count is at most 2^{O_ell(e log n)}. The pair bound contributes 2^{-r^2}2^{-(r/2)min(e,r)} per nonsingleton cluster, while a singleton contributes 2^{-r^2}. After representatives are counted, 2^{cn}2^{-cr^2}=2^{ct} is bounded. For e<=r the negative re term dominates the e log n entropy; for r<=e<=O_ell(r) the negative r^2 term dominates. There is at least one nonsingleton cluster in every bad tuple. Therefore the aggregate bad-tuple contribution is o(1), which is exactly what the factorial-moment argument needs.

The separated tuples account for asymptotically all ordered distinct index tuples. Complementary supports are correctly identified, giving 2^{n-1} indices and the essential mean factor 1/2. Noncentral supports can be discarded by the actual all-support first-moment bound with at least n/2 unrestricted rows. Poisson factorial moments determine the law. The source threshold theorem at r-1 and upper bound at r+1 then give the two-point law for the maximum.

## Applications

The graph code C_Q={(x,Qx)} is self-dual because Q^TQ=I. Its subcode supported on the matched erased set A_S has dimension b_S, so the ambiguity count is 2^{b_S}. The Schmidt-rank formula for the uniform code state follows by quotienting C by its two supported subcodes, with disjoint cosets on both sides. Complementary nullity gives entropy n-2b_S. These are exact consequences for the specified code/state ensemble and matched cuts; they should not be described as assertions about arbitrary self-dual codes or all stabilizer ensembles.
