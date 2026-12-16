# Independent proof review

**Date:** 29 November 2026.  
**Repository snapshot:** `a385421fbe12f2b79297ad0fd97522313ce7b692`.  
**Reviewed claim:** Fix any `t` of the `n` coordinate pairs, where `0<=t<=n`. Uniform binary orthogonal graph codes, followed by independent fair swaps within just these allowed pairs, approximate the uniform law on all labelled binary self-dual codes of length `2n`, with total variation at most

`min(1, 8 (sqrt(3)/2)^t sqrt(1+2^(t-n)))`.

In particular the bound is at most `min(1, 8 sqrt(2) (sqrt(3)/2)^t)`. Along sequences with `n` tending to infinity, the total variation tends to zero **if and only if** the number `t` of allowed pairs tends to infinity. A bounded number of allowed pairs leaves a nonvanishing bias.

This review was performed independently of the theorem's initial derivation. It checked the complete technical proof underlying the paper. **No mathematical gap was identified.** This is an internal mathematical review, not an external referee report or a Lean kernel verification.

The assembled `paper.tex` was subsequently reviewed, including the exact fixed-`t` profile and the additional consequences. Its row-vector convention for generator matrices and column-vector convention for frames are consistent; left and right principal nullities are explicitly reconciled. A source scan found no missing or duplicate theorem labels.

## Main checks

1. **Exact change of measure.** Averaging a uniform graph-chart law over the subgroup of `2^t` allowed coordinate-pair swaps gives the likelihood `I_t(C)/(2^t p_n)`. Here `I_t(C)` counts information transversals that keep the forbidden pairs fixed, and `p_n` is the chart probability under the uniform self-dual-code law. The argument does not assume that the swaps act freely.

2. **Mass formulas and variance.** The quotient by the all-one vector identifies binary self-dual codes with Lagrangians in a symplectic space of dimension `2n-2`, giving `prod_{i=1}^{n-1}(2^i+1)` codes. The orthogonal-group recurrence gives the stated chart probability. Counting pairs of allowed transversal events gives normalized variance exactly `A_(n,t)/p_n-1`, where `A_(n,t)` averages principal-minor invertibility probabilities with minor size distributed as `Bin(t,1/2)`.

3. **Regular frames in characteristic two.** The sequential count correctly includes pairing with the all-one vector as the norm constraint. At most `2^(i+1)` choices at step `i` destroy regularity. A nonregular full-rank frame has a unique nonzero coefficient vector representing the all-one vector, which proves the separate upper bound for such frames.

4. **Orbit transitivity.** In odd dimension, projection along the all-one vector reduces the problem to symplectic extension. In even dimension, appending one unit coordinate and that unit vector to the frame preserves regularity; the odd-dimensional extension fixes the appended unit vector and restricts to the required map. This deals explicitly with the characteristic-two issue instead of applying an unjustified version of Witt's theorem.

5. **Kernel moments.** The numerator counts all full-rank frames in the complementary coordinate support; the denominator counts regular frames in the full ambient space. The distinction is maintained correctly. Writing the two support sizes as `s<=u`, the normalized moment error in the relevant range is at most `2*2^(2j-u)`.

6. **Finite inversion and constants.** The truncated Gaussian-binomial identity supplies actual alternating upper and lower bounds for the zero-nullity probability. Comparing these bounds to the independent matrix model gives `44*2^-u + 16*2^-s + 2^-s`, hence at most `64*2^-s` when `s<=u`. Complementary principal nullities extend the estimate to every support size.

7. **Upper bound with only `t` allowed pairs.** For `B~Bin(t,1/2)`, the expectation of `2^-min(B,n-B)` is at most `(3/4)^t + 2^-n(3/2)^t = (3/4)^t(1+2^(t-n))`. Combining this with `p_n>=gamma>1/4` yields normalized variance at most `256(3/4)^t(1+2^(t-n))`, and then the stated total variation bound by Cauchy--Schwarz.

8. **Necessity and the infinite-product lower bound.** Let `W` be the output coordinates of the `k=n-t` forbidden pairs, and put `B=dim(C intersect V_W)`. Every sampled graph, even after the allowed swaps, has `B=0`. Under the uniform self-dual-code law, the exact `r`th Gaussian-binomial moment is the number `T_k(r,0)/|GL_r(2)|` of isotropic `r`-planes in the coordinate support, multiplied by `prod_{i=n-r}^{n-1}(2^i+1)^-1`. For fixed `t,r` and increasing `n`, the frame count shows that this tends to `2^(-tr)/|GL_r(2)|`. These are the limiting moments of the kernel of an independent uniform `(m+t) x m` binary matrix. The finite Gaussian-binomial brackets may first be passed to the limit for fixed truncation `J`; their limiting gap is `2^(J(J-1)/2-tJ)/|GL_J(2)|`, which tends to zero as `J` increases. Consequently `P_mu(B=0)` tends to `Gamma_t=prod_{j=t+1}^infinity(1-2^-j)`, and `liminf d_TV >= 1-Gamma_t >0` for fixed `t`. Any bounded subsequence of `t(n)` has a constant subsequence, proving the necessity direction. At `t=0` the lower bound agrees with the exact unswapped-chart limit `1-gamma`.

9. **Independent finite lower-bound check.** For a uniform self-dual code let `Y` count the nonzero codewords supported in the same `W`. For `n>=3` and `k>=2`, its first moment is `a=(2^(k-1)-1)/(2^(n-1)+1)`. Its second factorial moment is `b=M_k/((2^(n-1)+1)(2^(n-2)+1))`, where

   - `M_k=(2^(k-1)-1)(2^(k-2)-2)` for odd `k`;
   - `M_k=(2^(k-1)-2)(2^(k-2)-1)` for even `k`.

   These count ordered distinct orthogonal nonzero even-weight vectors: the even-weight space is nondegenerate alternating for odd `k`, and has the one-dimensional all-one radical for even `k`. Since `W` is a proper coordinate support, two such vectors remain independent modulo the global all-one vector. The two containment probabilities therefore use exactly the stated Lagrangian denominators. Cauchy--Schwarz gives the valid finite bound `d_TV>=P(Y>0)>=a^2/(a+b)`. For fixed `t`, this tends to `1/(2^t+1)`, independently confirming a weaker version of the product lower bound.

10. **Exact residual-bias profile.** Integrating the positive part of the likelihood difference under the sampled law yields `E_graph (1-2^t p_n/N_t(Q[J]))_+`. The number `I_J` is invariant under allowed swaps, so this change of law is legitimate even when some codes have zero likelihood. For fixed `t`, the first `t` columns of `Q` are uniform on the regular Gram fibre with Gram `I_t`; specifying their top block leaves a complementary Gram problem. The union bound `(2^t-1)2^((n-t)(t-1))` for rank-deficient complementary blocks is negligible relative to the regular-frame count. Thus the fixed block tends to a uniform binary matrix. This proves the stated finite-sum limiting profile. The special values `D_0=1-gamma`, `D_1=1-3 gamma/2`, and `D_2=(13-21 gamma)/16` are correct.

11. **Additional consequences.** The direct large-kernel estimate correctly counts isotropic planes and unions over complementary pairs; its powers of two cancel as stated. The independent-representative induction proves reachability when every pair may swap. For the normalized code state, quotienting by the two shortened subcodes gives `2^(n-2b_S)` equal Schmidt coefficients, so the matched-cut entropy `n-2b_S` is correct. None of these arguments requires an imported Poisson limit.

## Scope

The theorem is unconditional. It does not use RH, GRH, or the incoming report's multi-support Poisson claim. Its inheritance from the repository is the finite-field frame-and-kernel-moment method.

The full randomized law is compared on **labelled codes**. For an unswapped orthogonal graph, the transfer applies to statistics invariant under the allowed coordinate-pair swaps, including Hamming weight enumerators and minimum distance. Uniformity over equivalence classes of codes is a different assertion. The error is additive, so conditioning on rare events, including the doubly-even ensemble, requires further argument. The divergence criterion is sharp, but neither the exponential rate nor the numerical constant is asserted optimal.

The exact checks accompanying the paper are finite consistency checks; the general result rests on the mathematical proof. No complete Lean formalization or independent external review is supplied.
