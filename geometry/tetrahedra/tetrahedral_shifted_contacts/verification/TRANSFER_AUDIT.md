# Scalar and transfer audit

## Fixed result and scope

The final target is

\[
\theta=\frac{102191}{62500}=1.635056,
\qquad
v_*\le\left(\frac{45562500}{102191}\right)^{1/3}
=7.63950053336333242362023980476228\ldots.
\]

This note audits the analytic transfer and its exact scalar prerequisites. Completeness of the exhaustive finite traversal is a separate proof obligation, documented by the finite-run audit. No exploratory 1.64 result is used in this target.

## Provenance

The finite premise uses the support-coupling attachment's `verify_contacts.cpp`, unchanged, at command-line parameters

`327 200 16922 8192 16922`.

These mean finite threshold `327/200`, retained depth `16922/8192`, and the same depth as the gap parameter; the code's resulting rational volume ceiling is `35343/10000`. The source and record checkers confirm that the source SHA-256 agrees with the fresh run manifest and that its recorded parameters match these values.

The reflected-simplex mixed-volume identity and sharp complementary-excursion sum estimate are taken from useful analytic ideas in the support-compatibility and tangent-refinement attachments. Their proofs are reproduced in the new transfer section. The stronger weighted tangent and shifted-product estimates are proved in the new depth section.

The transfer retains the positive centroid offset by replacing each excursion with `(lambda*b-u)_+`, where `u=(1-lambda)/3`. The clipped-pair lemma and elementary-cap difference lemma are new analytic reductions. They are proved for the whole real parameter domain, and are not numerical sampling assertions.

## Audited mathematical points

- The weighted Cauchy inequality implies `sum(w*p) >= L^2/3` from the product-support tangent `sum(w/p) <= 3`. Centering gives the claimed covariance lower bound.
- The improved cubic estimate in the small-variance argument is valid: in the sign pattern `A,-b,-c`, `A>=b+c` and `A<a*t` give the factor `a*t/3`; the intermediate inequality reduces to `2bc<=b^2+c^2`.
- The shifted-product identity is exact. The negative cubic product satisfies `C>=-(4/25)S`, and the positive coefficient `1-d` permits discarding the product-surplus term.
- The row lower bounds stay positive on the whole auxiliary cube; their logarithmic derivative is positive using the displayed rational estimates. The resulting product argument therefore proves the strengthened corner polynomial uniformly.
- Clipping an effective excursion at zero preserves the required row lower bound. Both positive, exactly one positive, and both zero cases are covered explicitly in the complementary-pair lemma.
- The elementary-cap transfer uses the global difference bound `(theta-theta0)/theta`, including the transition where either cap equals one.
- The normalized contacts attain the true opposite depths of `B=lambda*K+(1-lambda)*P`. Thus the mixed-volume contact-defect estimate is applicable to `B`; it does not assume that `B` has the same minimum enclosing tetrahedron as `K`.
- The strict inequality in the final defect comparison follows from `r<R` and monotonicity in `lambda` on `lambda>D/(R-1)`. The corner comparison likewise uses `r<R` and `G<R`.

## Exact depth authorizations

The polynomial used at both stages is

\[
\Psi(e)=2-6e+\frac{36}{5}e^2-\frac{608}{125}e^3
+\frac{1208}{625}e^4-\frac25e^5+\frac4{125}e^6.
\]

At the finite stage,

\[
e_0=\frac{538}{8192}=\frac{269}{4096},\quad
2+e_0=\frac{16922}{8192},
\]

and the exact margin is

\[
\Psi(e_0)-\frac{327}{200}
=\frac{493429507539089678237}{737869762948382064640000}
=0.000668721680052917\ldots>0.
\]

At the transfer stage, `e=41121/625000`, and

\[
\Psi(e)-\frac{102191}{62500}
=\frac{315142305827575685536787410221}
{1862645149230957031250000000000000000}
=1.69190737139433\ldots\times10^{-7}>0.
\]

Both depths lie in the required interval `[321/5000,7/100]`; both thresholds are below `4107/2500`. Thus the stronger lemma's lower restriction on `e` has not been omitted.

## Checks and records

`code/check_weighted_tangent.py` verifies the exact analytic identities and signs for the weighted tangent and shifted-product arguments. `code/check_transfer.py` verifies every scalar condition of the transfer, including both factored and expanded forms of the strengthened polynomial, sharp reflected-budget ceiling, corner and defect budgets, and the simplification `729/theta=45562500/102191`.

All proof decisions in these scripts use Python `Fraction`. Decimal and floating-point conversions are confined to reported displays. `code/check_constants.py` checks both depth authorizations and the rational decimal brackets; `code/check_records.py` checks the source and parameter provenance and complete primary coverage. The scalar checkers do not replace the mathematical proofs or a fresh finite traversal.

The final exact transfer conditions all have strictly positive margins. They are reproduced as exact fractions in `verification/transfer_checked.json`. Relative to the strongest supplied endpoint, the decrease is `0.00788286502566484610...`, reducing the interval width above `9/2` by `0.250457730370558826...%`.
