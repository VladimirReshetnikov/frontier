# Retained-depth report audit

## Baseline comparison

The retained-depth attachment proves threshold theta = 81/50 and upper endpoint cube_root(450) = 7.663094323935531... . This is stronger than the reflected-budget attachment's final threshold 319/200 and upper endpoint 9(200/319)^(1/3) = 7.702924011972... .

## Mathematical review performed

I read the retained report's main geometric reductions and its main exact verifier. The following parts are consistent on review: minimum enclosure position; mixed-area grouping and corner determinant; complementary excursion competitors; product-support points; the stated original depth-gap inequality; retained-depth normalization; the pairwise contact-defect estimate including the arbitrary-contact limiting argument; sum-preserving row polygons and minimum-coordinate chambers; fixed-candidate quantifier order; affine minimization over the depth-sum plane.

The primary C++ integer scaling agrees with the claimed certificate: dividing its final objective by RD*TD*Q*S^3 yields the advertised Phi. Chamber edge selection remains fixed within a node. A single candidate must survive every row-vertex tuple. The per-case cap mapping covers all three complementary matchings and both orientations. I did not replay the full original forest; the full-execution records remain evidence supplied by the attachment. No new independent kernel formalization is claimed.

## New analytic results

1. strengthened_depth_gap.tex proves Gamma(e)=2 H_h(3+q), with q=(2/25)e^2 and h=e-q, for all 0 <= e <= .09. This strengthens the original 2(1-e)^3 inequality. It is an unconditional geometric implication L <= 3+e => r^3/27 >= Gamma(e).
2. conditional_depth_gap.tex proves the stronger diagonal gain q=(31/200)e^2 under the hypothetical target r^3 < 27 theta, theta <= 13/8, and e <= .07. It authorizes e=553/8192 and retained D=16937/8192 at theta=13/8.
3. Both exact scalar checkers completed successfully. These analytic results authorize a normalization; neither independently proves a larger universal enclosure threshold without the corresponding finite contact certificate.

## Deliverables

- strengthened_depth_gap.tex
- check_strengthened_depth_gap.py
- strengthened_depth_gap_checked.json
- conditional_depth_gap.tex
- check_conditional_depth_gap.py
- conditional_depth_gap_checked.json

## Independent analytic review

The reflected-budget audit agent independently checked the unconditional strengthened gap and then fully reviewed the conditional lemma. That review confirmed the original-depth elementary cap, the product-entry bound, the logarithmic inequality, the contact variance bound, the tangent/Cauchy estimate, the exact squared margin, and the absence of circularity. Both choices of retained depth are therefore independently reviewed at the analytic layer.

## Independent audit of the frozen certificate-transfer theorem

The new certificate-preserving transfer theorem was independently reviewed in full. Its frozen new target is theta=8101/5000=1.6202, giving universal upper endpoint

    9(5000/8101)^(1/3) = 7.662778996212192... .

The theorem reuses the completed finite contact alternative in the supplied retained-depth attachment at exactly its original parameters

    theta0=81/50, D0=16939/8192, R0=881/250.

It does not claim a new exhaustive traversal at theta=1.6202. Its new proof consists of the independently reviewed conditional tangent-depth gap, a contraction that recovers all hypotheses of that original finite theorem, a sharper reflected mixed-volume bound that excludes the old corner alternative, and the original-body volume comparison excluding its defect alternative.

Frozen transfer constants:

    e1=561/8192, D1=16945/8192, kappa=D0/D1=16939/16945,
    R=8809/2500=3.5236, G=523/250=2.092,
    M=kappa*R+(1-kappa)*G,
    q=(31/200)*e1^2, h=e1-q, Gamma_conditional=2*H_h(3+q).

The conditional gap requires theta<=13/8 and e1<=7/100. Both conditions hold. All rational transfer comparisons were independently executed with Python Fractions and were strictly positive:

- Gamma_conditional-theta = 5307952257322200403049619 / 1208925819614629174706176000000.
- theta0-[1+kappa*(theta-1)] = 1661/84725000.
- 2*(1-kappa)/3-(theta-theta0) = 611/16945000.
- (G+3)^2-16*theta = 329/62500.
- R^3-27*theta = 43144129/15625000000.
- 27*theta0-M^3 = 814745289213321369209/76022954822265625000000.
- R0-R = 1/2500.

The proof does not assume that the contracted body B is in minimum-enclosure position. The original-body mixed-pair inequalities transfer to the paired excursions of B by an elementary quadratic contraction inequality. The stronger elementary upper row caps follow from points of B that still lie inside the original K. The corner inequality retains the minimum enclosure of K and uses the sharper mixed-volume budget of the centroid-interpolated contact triangles. The defect estimate requires only P subset B subset K. These dependency distinctions were checked explicitly.

The old five-rectangle cover and all original finite constraints are restored before its finite theorem is invoked. The original finite theorem's supporting exhaustive records remain an inherited computational dependency; this audit does not claim a new independent full replay of that forest or a proof-assistant formalization.
