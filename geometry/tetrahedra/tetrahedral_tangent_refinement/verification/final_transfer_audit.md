# Independent audit of the final frozen transfer

## Statement and computational dependency

The final target is theta = 162511/100000 = 1.62511. It gives

    v_* <= 9(100000/162511)^(1/3) = 7.655053939568935... .

This deduction depends on the completed 729-case finite contact alternative at

    theta0 = 13/8, D0 = 16934/8192, R0 = 3528/1000.

The analytic transfer does not require an additional exhaustive traversal at the final target. Its scalar checker does not replace the required completed base forest. The base alternative has now been established by all 729 completed runs; the complete release record is in main_certificate_checked.json and fine_forest_independent_checked.json.

## Extension of the conditional tangent gap

The proof previously stated for theta <= 13/8 remains valid for theta <= 813/500 = 1.626. Its only use of that upper limit is to obtain the original coordinate cap

    (1+alpha_j)^2 <= 3 theta < (221/100)^2.

At the enlarged endpoint,

    (221/100)^2 - 3(813/500) = 61/10000 > 0.

The assumptions e <= 7/100 and L <= 3+e, the product-entry estimate p_j < 27/20, the logarithmic variance bound, the depth-contact variance bound, and the Cauchy contradiction are all unchanged. Thus the diagonal gain q = (31/200)e^2 and the conditional threshold Gamma(e) = 2 H_(e-q)(3+q) hold with the larger theta range. This extension does not use the finite contact theorem.

## Frozen transfer constants

    theta = 162511/100000,
    e1 = 553/8192,
    D1 = 16937/8192,
    kappa = D0/D1 = 16934/16937,
    R = 352709/100000,
    G = 21/10,
    M = kappa R + (1-kappa) G = 2986702103/846850000.

The final theta is less than 813/500, and e1 is less than 7/100.

All required comparisons were independently checked using Python's Fraction arithmetic:

- Gamma(e1)-theta = 111650722776151554197611331 / 1208925819614629174706176000000 > 0.
- theta0-[1+kappa(theta-1)] = 613/846850000 > 0.
- 2(1-kappa)/3-(theta-theta0) = 13693/1693700000 > 0.
- (G+3)^2-16theta = 103/12500 > 0.
- R^3-27theta = 312995536829/1000000000000000 > 0.
- 27theta0-M^3 = 3735162416183336798353273/607322646119125000000000000 > 0.
- R0-R = 91/100000 > 0.

The base nine-rectangle cover was checked at its actual base threshold 13/8; no old five-rectangle cover is substituted.

## Geometric dependency audit

Under a hypothetical final-target counterexample, the enlarged conditional tangent-gap theorem forces original depth sum greater than D1. Set lambda = D0/(L-1), so lambda < kappa. The contacts c_i = lambda p_i + (1-lambda)f_i, with f_i opposite facet centroids of P, lie in B = lambda K+(1-lambda)P, minimize their respective coordinates there, and have total depth D0.

The original K paired-excursion inequalities imply the paired excursions of B satisfy every mixed-pair inequality at theta0, using the exact scalar contraction bound. The nine base rectangles therefore cover them. Their contact lower bounds are the base finite theorem's lower bounds. The original-K elementary corner constraints at lambda p_i+(1-lambda)v_j, together with the centroid interpolation margin, recover all upper row bounds and depth caps at theta0.

For the corner alternative, the contact triangles belong to lambda K+(1-lambda)(-P/3). The reflected mixed-volume identity and the sharp complementary-excursion sum bound yield budget at most M, with M^3 < 27theta0. The original K remains the body in minimum-enclosure position throughout this argument; no minimum-position assumption is imposed on B.

For the defect alternative, P subset B subset K suffices for the pair-defect inequality. Since r < R < R0, its positive defect sum is strictly less than R0-(1+D0). Both conclusions of the base finite theorem are therefore excluded. The resulting contradiction proves the final bound once that base finite theorem is established.

No further parameter optimization is part of this audit.
