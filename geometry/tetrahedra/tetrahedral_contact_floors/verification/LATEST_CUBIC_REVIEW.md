# Review of the late cubic-amplification report

Read the complete main manuscript of **Cubic Contact Amplification and Sharper Tetrahedral Enclosures**, including its two unused extensions, and compared it with the frozen two-depth paper. No change to our theorem or certificates is needed. This review does not claim a fresh replay of the late report's analytic package.

## Numerical comparison

The late report has `e=689/10000`, `Gamma=20689/10000`, `theta=13565334/8265625`, and

\[
U_{\rm cubic}=(2008546875/4521778)^{1/3}
=7.629994853874368535492671749883\ldots.
\]

Our frozen result has `Gamma=2069/1000` and `theta=8139434/4959375`. Exactly,

\[
\theta-\theta_{\rm cubic}=1168/24796875>0,
\quad U_{\rm cubic}^3-U^3=117299137500/9201178398413>0.
\]

The decrease of the upper endpoint is `0.0000729937671062385473491...`, or `0.00233207307085139...%` of the late report's interval width above `9/2`. The old comparison with the depth-profile report may remain as a historical row, but the primary baseline and abstract must now use this late report.

## Shared ingredients that require explicit credit

The late report explicitly proves or uses all of the following:

1. **Moving contact floors.** Its greatest-depth section retains the actual total `L` in the common floor `(L-2B-theta)_+` and the distinguished floor. Its ordered-weights subsection uses nondecreasing, 1-Lipschitz floors to obtain the same endpoint correction `(L_*-L)/ell`.
2. **Formal reciprocal weights need not be attainable contacts.** It proves the signed reciprocal identity for `(M,L-M-rho,rho)` and removes the unnecessary contact-box feasibility restriction. Only nonnegative endpoint weights are needed for the convex dual.
3. **The positive logarithmic derivative in the diagonal dual.** Its test is `1-mu/ell+nu*beta/(1+beta*L_*/3)>0`; the older `mu<ell` requirement is not imposed.
4. **The complete quadratic and cubic gap-row expansion.** Its full-row lemma is exactly the form used in our `U_i`, with a coordinate lower barrier in the quadratic coefficient.
5. **Separate concavity and sixteen vertices for full rows.** Its lemma already permits arbitrary four lower deficit endpoints. Our distinction is deriving two forced deficits from second-depth geometry, not generalizing that vertex lemma to two deficits.
6. **The additional deepest-contact floor `(L+2)/3-theta`.** It is proved in the late report's discussion but is explicitly unused in its frozen certificates. Our frozen geometry does use it.
7. **The saturated scalar transfer with strictness from actual depth.** Both papers use the same finite premise and explain the zero conservative pair-endpoint margin through `D_orig>Gamma`.

The sharp variance envelope and affine pair bound remain credited to the earlier sharp-support report, as the late report itself does.

## What distinguishes the present certificate

The late report conditions only on the greatest depth, using 63 one-dimensional intervals, 126 diagonal certificates, and 1,008 box vertices at `Gamma=2.0689`. It does not split the second greatest depth.

Our 29 greatest-depth bands have seven base cases and 22 low/high second-depth pairs. The low case improves the deepest cap and the common floor to `(L-B-s-theta)_+`; the high case forces a second distinct diagonal deficit. Each branch has its own common diagonal shift. This gives the already verified 51 boxes, 94 distinct duals, and 816 vertices at `Gamma=2.069`.

Our derivative test also uses the slightly sharper denominator `1+beta*(L_*-d)/3`, justified on the excluded region `d_i>d`; the late report uses `1+beta*L_*/3`. This is a precise technical distinction, but no isolated numerical gain should be assigned to it without a separate experiment.

## Useful additional ideas in the late report

### A mixed excursion-depth restriction

Its proposition proves, for distinct `i,j,k,l` in original minimum-enclosure position,

\[
b_{ij}+b_{ik}+\alpha_l\ge1.
\]

I checked the proof: the four normals `u_i+u_j`, `u_i+u_k`, `u_l`, `-u_i` sum to zero, have determinant magnitude 32, and have total support `16+8(b_ij+b_ik+alpha_l)`. The four-normal volume formula and minimal volume `72` give the inequality. The reflected form is correctly weakened to

\[
b_{ij}^{\#}+b_{ik}^{\#}+a_l\ge(5\lambda-2)/3.
\]

This is absent from our current paper and is suitable for a cited future-work paragraph. It must not be imposed with right side `1` on the reflected hull. Neither report's accepted upper-bound certificate uses it.

### A concave quadratic improvement of the row envelope

The report proves that a recertified envelope

\[
R_\rho(t)=A-\sigma t+\rho t(d-t),\qquad \rho\ge0,
\quad\rho d\le\sigma,
\]

allows `U_i` to be replaced by `U_i+rho*delta_i*(d-delta_i)`. The factors become separately concave and remain positive, so their logarithms retain the sixteen-vertex reduction. I checked the monotonicity, composition, and degree argument; exact Bernstein verification remains possible with degree at most 21. This can help at forced deficit endpoints strictly between 0 and `d`. It is not used in either frozen certificate and deserves citation as a concrete future refinement.

The late report also certifies the slightly stronger coordinate barrier `5/8` at the same `beta=13/5`, `E=7/100`; our accepted row expansion uses `31/50`. That is a useful possible numerical refinement, not a new geometric principle. It changes nothing at a vertex with only one nonzero deficit, because the quadratic terms there vanish.

## Suggested manuscript edits

Use a new bibliography key `Cubic` for the exact title above and retain the supplied filename from the input provenance.

- **Introduction / novelty:** add: “The final supplied report \cite{Cubic} already retains the total-sum dependence of the contact floors, the positive logarithmic derivative of the diagonal dual, and the full cubic row expansion. The additional geometric step here is a closed split at the second greatest depth, which couples two contact rows and gives branch-specific deficit boxes.”
- **Moving-floor subsection:** cite `Cubic` for the monotone Lipschitz endpoint argument and the reciprocal identity without feasible comparison weights.
- **Dual subsection:** credit `Cubic` for retaining the logarithmic derivative; explain our `L_*-d` denominator as the stated slightly sharper comparison on `d_i>d`.
- **Full-row subsection:** replace the unqualified “the supplied report discards these terms; we retain them” framing with: “The depth-profile report \cite{Profiles} truncates this expansion after degree one. The late cubic-amplification report \cite{Cubic} retains every degree. We use that full expansion on the deficit boxes supplied by the second-depth split.”
- **Depth comparison:** compare `2.069` primarily with `2.0689`, retaining `2.0688` only as the earlier profile threshold.
- **Discussion:** add the two unused extensions above with their attribution and explicitly state that they are not premises of the current bound.
- **Abstract, comparison table, gain macros, source inventory, README/proof status:** update the strongest-input endpoint and count of actual supplied top-level reports. The finite dependency and every current theorem parameter remain unchanged.

No main-paper file was edited in this review.
