# Analytic proof audit

## Weighted tangent diagonal cap

- The bound is for a hypothetical counterexample in the original minimum-enclosure position, not a claim that an interpolated body has the same minimum enclosure.
- Its explicit range is `theta <= 4107/2500`, `321/5000 <= e <= 7/100`.
- If `L=3+t` has `t <= e-e^2/5`, the diagonal bound follows immediately from `d_i <= t`. The nontrivial branch has `t > 19/300`; this range is required for the auxiliary polynomial sign.
- Weighted Cauchy is applied with nonnegative weights `w_j`, so zero contact coordinates cause no division problem: the only denominators are the strictly positive product-support coordinates `p_j`.
- The centering identity is `sum(w_j p_j) - L(1+S/3) = sum((w_j-L/3)(p_j-1-S/3))`.
- The positive-cubic case `u=(A,-b,-c)` uses `A=b+c+S >= b+c` and `A < (53/100)t`. The inequality `bc/(b^2+bc+c^2) <= 1/3` is equivalent to `2bc <= b^2+c^2`.
- All scalar polynomial identities and sign margins were checked with exact `Fraction` arithmetic by `code/check_weighted_tangent.py` (PASS), and the weighted lemma was independently reviewed by separate analytic and geometry reviews.

## Improved shifted product bound

- For `C=prod(p_j-1)<0`, the product constraint gives `U=sum(p_j-1)^2 <= 2S+S^2`. AM-GM on three squares then yields `|C| <= (4/25)S` on `0 <= S <= 7/100`.
- The key exact identity is `prod(p_j-d)=(1-d)^3+(1-d)(prod p_j-1)-d(1-d)S+d C`.
- The shifted row argument uses actual gaps `G_ij=x_j(q_i)-x_j(q_j)>0`; positivity follows from `X_ij>7/10` and `d<=7/100`.
- Its common lower bounds remain positive on the full artificial cube of diagonal slacks. Thus monotonicity of the product of affine lower bounds is valid even when parts of that cube are not geometrically realizable.
- The eight directed three-cycle products contain each of the twelve off-diagonal gaps exactly twice. Their AM-GM yields one corner determinant at least `2A`.
- The final authorized polynomial is `Psi(e)=2-6e+(36/5)e^2-(608/125)e^3+(1208/625)e^4-(2/5)e^5+(4/125)e^6`.

## Shifted certificate transfer (independent review)

The clipped-excursion transfer in Section 10 of the paper was reviewed separately from its derivation.

- Effective pair quantities `beta_ij=(lambda b_ij-u)_+` need not be actual excursions of the interpolated body. This is harmless because the finite contact theorem needs only its numerical lower row inequalities and a covering cap array. The actual interpolated body and contacts still supply the geometric defect bound.
- The lower inequalities `Y_ij>=u` and `Y_ij>=a_i+a_j-lambda b_ij+u` prove the needed effective-cap lower bound in both clipping branches.
- The clipped-pair expansion is exact. If both clipped quantities are positive, `lambda(b+c)>2u` makes the extra bracket nonpositive. If only one is positive, the endpoint cap gives the stated bound.
- The maximum of `min(1,theta/s)-min(1,theta0/s)` over `s>=1` is `(theta-theta0)/theta`, attained at `s=theta`.
- Summing the three recovered upper row caps gives the inherited individual depth cap because the `N` row sum equals `1+a_i`.
- For the defect budget, replacing `r<R` first is legitimate and strict. The resulting quadratic is increasing over the entire interval from the actual `lambda` to `kappa`, since `lambda=D/A>D/(R-1)`.
- No error was found in the shifted transfer proof. Its numerical endpoint still requires the relevant finite theorem to be completed at exactly the stated base parameters.
