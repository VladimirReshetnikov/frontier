# Independent manuscript review

Reviewed `output/tetrahedral_mixed_budgets/tetrahedral_mixed_budgets.tex`
while the complete finite execution was still running and its count macros
were intentionally pending. This review does not assert that that pending
execution has completed.

## Mathematical findings

No new mathematical gap was found in the stated geometric reductions,
the mixed support budget, its coupled monotonicity argument, the direct
five-rectangle transfer, the stronger row-cap maximum, the corner/defect
transfer, or the supplementary support-circuit and adjustable-reflection
propositions.

The mixed support theorem correctly allows two disjoint excursion
perturbations with nonnegative weights x,y and x+y<=1. Its determinant
factor is `(1+xb)(1+yc)` and its support budget is
`3|P|[(1-x-y)L+(x+y)r]`.

The scalar transfer matches the independently checked final parameters.
Every displayed lower margin in the scalar table is strictly below the
corresponding exact margin. The decimal upper endpoint, gain, and interval
width reduction are consistent with the independent integer brackets.

The piecewise analytic amplification applies separate concavity only
inside the subdivided boxes, as required. The matrix entries and finite
contact alternatives have the correct scaling and outward thresholds.

The lower endpoint proof is valid: zero-sum normal columns normalized by
half their l1 norm are convex combinations of directed incidence columns;
reduced incidence determinants are 0 or +/-1.

## Concrete attribution corrections

1. The paragraph following the diagonal-dual proof says the condition
   `mu<ell0` was used in `Cubic,Profiles,Coupled`. The cubic-amplification
   report already replaces that condition by the positive derivative
   test retained here. Remove `Cubic` from this particular citation or
   explicitly attribute the earlier condition and the later refinement.

2. The opening of the pair-defect section calls its source the
   "reflected-contact-hulls report" but cites the three current reports.
   Replace this with "the supplied reports reconstruct the following
   estimate", unless the embedded original report is separately cited.

3. The sharp-variance paragraph similarly names a "sharp-supports report"
   but cites `Cubic,Profiles,Coupled`. State that this method is inherited
   through the supplied reports, or add the original source citation.

4. The repeated triple citations in the introduction to the maximum-depth
   profile section are awkward and obscure attribution. One sentence
   attributing the profile architecture to `Profiles`, the coupled caps
   and full expansion to `Coupled`, and the strengthened dual/lower caps
   to `Cubic` would be clearer. This is editorial, not a mathematical gap.

## Reproducibility and proof-status scope

The manuscript accurately distinguishes the independent analytic/scalar
checks from a second independent complete finite traversal. It explicitly
states that hashes and tree-count identities alone do not prove the finite
theorem. The prose asserting a complete new 125-case execution is justified
only after the ongoing complete run passes and all records are packaged.
The pending macros are intentional at this stage.

The independent scalar checker verifies fixed outward budgets using exact
integer-power comparisons, and constructs new endpoint brackets by integer
bisection. "Checks the outward budgets with integer-power comparisons" is
a slightly more precise description than saying it reconstructs those
fixed budgets by bracketing.

The complete-native reproduction CLI shown in the manuscript agrees with
the packaged runner and record-auditor arguments. The replay driver and
complete finite records were still being staged during this review; their
availability is a final packaging check, not an identified mathematical
error.
