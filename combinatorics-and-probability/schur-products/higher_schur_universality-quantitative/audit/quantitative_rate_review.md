# Independent review of the stretched-exponential rate

This was an additional automated mathematical review, not human peer review
or formal verification. The reviewed appendix was consolidated into
`sections/06_rate.tex`; its exponent `a_d` is called `b_d` in the final paper.

Reviewed the complete candidate appendix
`research/operator/quantitative_rate.tex` after the all-finite-field qualitative
proof. Verdict: the rate proof is valid as written, subject to the same
polynomial analytic-rank / partition-rank theorem used by the qualitative
argument. No additional conjecture is required.

## Parameters and exceptional-set count

Let a_d>0 be a valid partition-rank exponent. The choice

    alpha = 1/(4(a_d+1)),
    epsilon = exp(-m^alpha),
    M = floor(m^alpha/(8 log q))

is deliberately conservative and sufficient. The biased-function count gives
log_q|B| <= C m^{d-1+alpha a_d}. Uniformly for s<=2M+1,

    s log_q|B| = O(m^{d-3/4}) = o(D),
    D q^s epsilon <= O(m^d) exp(-3m^alpha/4+O_q(1)) = o(1).

Both are uniform over all permitted coefficient subspaces E_m. Since d>=2
and alpha<1/4, M^2=o(D) is automatic.

## Uniform inclusion errors

For growing s, the useful bound is not merely Delta_s=O(D epsilon). The
retained Gaussian factor is essential:

    Delta_s <= C D epsilon q^{-s(s+u-1)} + exp(-cD).

The good-subspace contribution follows from
[D choose s]_q <= gamma_infinity^{-1}q^{s(D-s)} and the relative error
O(D q^s epsilon). Constants in this estimate are independent of s in the
stated range.

For bad subspaces, the same span W=span(S intersect B) argument gives count
q^{rb+(s-r)D} and per-sample vanishing probability at most
q^{r-s}(theta+q^{s-r}epsilon). Replacing the parenthesis by a fixed
theta'<1 is justified uniformly. After raising to D+u, the positive
counting exponent rb is o(D), leaving exp(-cD). Summing at most 2M+1
possible r does not change that conclusion. The uniform-model inclusion
terms on bad subspaces also sum to exp(-cD).

## Growing Möbius inversion

Truncate dimensions at k<=M and the inversion at L=M. The good error in
the double sum has exponent

    j(j-1)/2 + kj - (k+j)(k+j+u-1)
      = -k^2-kj-j^2/2+(1-u)k+(1/2-u)j.

Its q-exponential is summable over all k,j>=0 for every fixed integer u.
This is the key improvement that allows M of order m^alpha instead of
order m^{alpha/2}. Hence the entire good inversion comparison costs only
O(D epsilon). The bad term has amplification exp(O(M^2)), which is
absorbed by exp(-cD).

For the truncation remainder at moment s=k+M+1, the uniform moment and
Gaussian factors give exponent

    -k^2-k(M+1)-(M+1)(M+2)/2-u(k+M+1).

Summing over k>=0 is O(q^{-M^2/2+O_u(M)}). The good Delta_s contribution
adds only s to this exponent and a factor O(D epsilon); the same quadratic
decay remains. The bad contribution is exp(-cD+O(M^2)). Thus both models'
total truncation errors are exp(-cM^2)+exp(-cD).

The first kernel moment bounds the dimension tails above M by Cq^{-M}.
All terms therefore combine to

    TV <= C [D exp(-m^alpha)+q^{-M}+exp(-cM^2)+exp(-cD)]
       <= C' exp(-c' m^alpha).

No exchange of an uncontrolled infinite limit and a growing truncation is
being made: the uniform Delta_s estimate explicitly covers every moment
used, through 2M+1.

## Consequences and limits

- Conditioning an iid generator matrix to have full row rank costs
  O(q^{m-N})=exp(-Omega(m^d)), so the stated code-defect bound follows.
- For systematic codes the same theorem is applied inside E_m^0, dimension
  D-m, with N-m=(D-m)+u random observations. The lower-dimensional
  comparison is essential; see the qualitative review.
- Sampling distinct points instead of iid points costs
  O((D+u)^2/q^m)=exp(-Omega(m)), which is also smaller than the claimed
  stretched-exponential bound.
- The bound is uniform only with q,d,u,delta fixed. The proof gives no
  useful small numerical onset m_0 without explicit large constants from
  the partition-rank theorem. Presenting the result as a theoretical
  asymptotic rate is accurate.

The candidate appendix has no mathematical issue requiring correction.
