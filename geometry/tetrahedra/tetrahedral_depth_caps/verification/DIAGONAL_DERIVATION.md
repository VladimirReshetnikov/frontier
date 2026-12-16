# Exact diagonal bounds for the final tetrahedral candidate

The final constants are

\[
\theta_* = \frac{216324158}{132203125}
 =1.636301396052476\ldots,
\qquad e=\frac{1369}{20000}=0.06845,
\qquad \beta=\frac52.
\]

This module assumes minimum-enclosure position and the tilted tangent/product lemma already reconstructed in the supplied local-envelopes report. It also uses the new mean-retention variance lemma verified separately by `research/root/check_sharp_variance.py`. Everything new below has been checked algebraically and with exact `Fraction` arithmetic.

## 1. A sharper ordinary-product loss coefficient

Write the three off-diagonal coordinates of a tilted maximizer as \(p_1,p_2,p_3>0\), their sum as \(s=3m=3+g\), their centered variance as \(W=\sum_j(p_j-m)^2\), and \(P=p_1p_2p_3\). The transformed product inequality is

\[
 (1+\beta m)^3P\ge\prod_j(1+\beta p_j).
\]

Putting \(D(m)=(1+\beta m)^3-\beta^3\) and using \(\sigma_2=3m^2-W/2\) gives

\[
 P\ge1-
 \frac{\beta^3(m^3-1)+\beta^2W/2}{D(m)}.
\]

If \(W\le wg\), then \(m^3-1=g(m^2+m+1)/3\), so

\[
 P\ge1-g\frac{N_w(m)}{D(m)},\qquad
 N_w(m)=\frac{\beta^3(m^2+m+1)}3+\frac{\beta^2w}{2}.
\]

For \(\beta=5/2\), the ratio \(N_w(m)/D(m)\) is strictly decreasing for \(m\ge1\) whenever \(w\ge0\). This is a direct derivative calculation, with no numerical root isolation. For \(t=m-1\),

\[
\begin{aligned}
 D'(m)N_w(m)-D(m)N'_w(m)
 ={}&\frac{15625}{192}t^4+\frac{15625}{32}t^3
 +\frac{9375w+81875}{64}t^2\\
 &+\left(\frac{13125w}{32}+\frac{169625}{96}\right)t
 +\frac{18375w+64625}{64}.
\end{aligned}
\]

Every coefficient is positive. The exact checker constructs the polynomial from \(D,N_w\), differentiates and multiplies them, and verifies this identity before checking signs. Consequently,

\[
 \boxed{P\ge1-c(w)g,\qquad
 c(w)=\frac{\beta^3+\beta^2w/2}{(1+\beta)^3-\beta^3}.}
\]

This improves the inherited estimate that separately substituted the largest possible mean in the numerator and the smallest possible mean in the denominator.

## 2. The variance bootstrap used here

The global coordinate/variance authorization from the supplied report gives

\[
 \ell<p_j<u,\quad
 \ell=0.629373,\quad u=1.496491,\quad
 W\le W_0g,\quad W_0=5.71801,
\]

uniformly for \(0\le g\le0.07\). These terminating decimals are exact rationals.

The new mean-retention lemma states that, if every centered coordinate is at most \(H\le1/2\),

\[
 W\le w(H)g,\qquad
 w(H)=\frac{2(1+\beta)^3}
 {(1+\beta)(1+2\beta)-[(1+\beta)^3-\beta^3]H/3}.
\]

For a proposed diagonal cap \(d_0\), assume by contradiction that the tilted diagonal is larger than \(d_0\). Since \(L\le3+e\), the corresponding row excess satisfies \(0\le g<q=e-d_0\). Starting with \(w=W_0\), repeat six times:

1. Choose the smallest multiple of \(10^{-12}\) whose square is at least \(2wq/3\), and call it \(H\).
2. Round \(w(H)\) upward to a multiple of \(10^{-12}\), and replace \(w\) by the smaller of the previous value and the new value.

The identity \(\sum_j(p_j-m)=0\) implies \((p_j-m)^2\le2W/3\), so every update is uniform over \(0\le g<q\), not only at the endpoint. Each \(H\) is smaller than \(1/2\); all denominators are positive. All square-root comparisons and roundings are checked exactly. The resulting product lower bound is

\[
 P\ge P_*:=1-c(w)q>0.
\]

## 3. The weighted AM-GM diagonal certificate

At an actual depth contact for coordinate \(i\), let its other three nonnegative shifted coordinates be \(w_1,w_2,w_3\). Suppose they are all at most \(M\), and \(M<L<2M\). Their sum is \(L\). After sorting \(p_1\ge p_2\ge p_3\), the smallest value of \(\sum_jw_j/p_j\) on this capped simplex occurs at \((M,L-M,0)\). The tilted tangent inequality therefore gives

\[
 \frac M{p_1}+\frac{L-M}{p_2}\le3-\beta d_i.
\]

For chosen positive rational \(x,y,\mu\), define

\[
 c=\frac{P_*}{xy},\qquad a_1=\frac cx,\qquad a_2=\frac cy.
\]

Then \(a_1a_2P_*=c^3\), and AM-GM yields

\[
 a_1p_1+a_2p_2+p_3\ge3c,
\]

\[
 (1-a_1)p_1+\frac{\mu M}{p_1}
 \ge2\sqrt{(1-a_1)\mu M},
\]

\[
 (1-a_2)p_2+\frac{\mu(L-M)}{p_2}
 \ge2\sqrt{(1-a_2)\mu(L-M)}.
\]

Adding these inequalities and using \(\sum_jp_j=L-d_i\) gives

\[
 (1+\beta\mu)d_i
 \le L+3\mu-3c
 -2\sqrt{(1-a_1)\mu M}
 -2\sqrt{(1-a_2)\mu(L-M)}.
\]

The hypotheses checked exactly are \(0<a_1,a_2<1\) and \((1-a_2)\mu<3-M\). They make the right-hand side increasing as a function of \(L\ge3\). Replace \(L\) by \(3+e\), bound both square roots downward to multiples of \(10^{-12}\), and divide by \(1+\beta\mu>0\). The final value is strictly below \(d_0\), contradicting \(d_i>d_0\).

The same proof is used three times, with the following exact rational parameters:

| Case | \(M\) | \(d_0\) | \(x\) | \(y\) | \(\mu\) |
|---|---:|---:|---:|---:|---:|
| General | \(277/125\) | \(626243/10^7\) | \(13960131/12500000\) | \(24803069/25000000\) | \(2770829/25000000\) |
| Low maximum depth | \(2643/1250\) | \(124129/2000000\) | \(27920929/25000000\) | \(100253613/10^8\) | \(12139449/10^8\) |
| Distinguished row | \(8641/5000\) | \(15097/250000\) | \(109738223/10^8\) | \(52592131/50000000\) | \(15147241/10^8\) |

The resulting values are:

| Case | \(q=e-d_0\) | Certified \(w\) | Diagonal upper expression | Positive margin |
|---|---:|---:|---:|---:|
| General | 0.0058257 | 4.325862182543 | 0.06262354041256674... | \(>75/10^8\) |
| Low maximum depth | 0.0063855 | 4.338347487586 | 0.06206363937467712... | \(>86/10^8\) |
| Distinguished row | 0.008062 | 4.373350092273 | 0.06038719154669170... | \(>80/10^8\) |

All finite decimals in the first two numerical columns are exact rationals. The upper expressions are decimal displays of exact fractions. Their exact values, all square-root bounds, and all six bootstrap steps are in `final_duals.json`.

## 4. Why the three contact caps cover every body

Let \(\alpha_j=-\min_K z_j\), let \(D=\sum_j\alpha_j\le2+e\), and set \(a=\max_j\alpha_j\). From the one-contact corner inequality,

\[
 1+\alpha_j\le\sqrt{3\theta_*}<M_G:=277/125.
\]

Because \(z_j\le1\) on the normalized body, every actual-contact shifted coordinate \(x_j=z_j+\alpha_j\) is at most \(M_G\). The exact squared margin is

\[
 M_G^2-3\theta_*=\frac{46319}{26440625}>0.
\]

Set the cut \(a_*=1393/1250=1.1144\).

If \(a\le a_*\), all actual-contact shifted coordinates are at most

\[
 M_L=1+a_*=2643/1250,
\]

so all four tilted diagonals are at most \(d_L=0.0620645\).

If \(a>a_*\), choose \(i\) with \(\alpha_i=a\). At an actual contact satisfying \(z_i=-a\), the one-contact corner inequality gives

\[
 z_j\le\min\{1,\theta_* /(1+a)\}\quad(j\ne i).
\]

Since \(a_*>\theta_*-1\), the second term is smaller than one. Also \(\alpha_j\le D-a\le2+e-a\). Consequently,

\[
 x_j\le 2+e-a+\frac{\theta_*}{1+a}
 <2+e-a_*+\frac{\theta_*}{1+a_*}<M_S:=8641/5000.
\]

The function in \(a\) is strictly decreasing. The final rational margin is

\[
 M_S-\left(2+e-a_*+\frac{\theta_*}{1+a_*}\right)
 =\frac{118742509}{447248460000}>0.
\]

The distinguished tilted diagonal is therefore at most \(d_S=0.060388\).

Every tilted diagonal is at most \(d=0.0626243\). Put \(\delta_i=d-d_i\). The two cases prove

\[
 \sum_i\delta_i\ge
 \min\{4(d-d_L),\,d-d_S\}
 =\boxed{\frac{22363}{10^7}=0.0022363}.
\]

This is the extra information used by the row-product amplification; it cannot be obtained from a uniform diagonal cap alone.

## Reproduction and scope

Run `python3 final_duals.py` from this directory. It imports only the local `certify_sharp_dual.py`, both using Python's standard library. It writes `final_duals.json` and prints every exact comparison. Numerical optimization was used only to suggest the rational values of \(x,y,\mu\), which are now hard-coded; SciPy is not required for verification.

The precise remaining geometric dependencies are the tilted tangent/product lemma, the one-contact corner lemma, the original global coordinate/variance bound, and the independently checked mean-retention variance lemma. No numerical optimization result is itself used as a mathematical premise.
