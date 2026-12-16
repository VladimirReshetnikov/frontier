# Explicit rational quadrature for the theta-tail detector

This note proves an ordinary-analytic explicit error bound and specifies a primitive-recursive rational evaluator. It is a blueprint for the missing PRA certificate lemmas; no Lean/PRA proof is asserted here.

## Statement

Let T>=1 be an integer, let j be 0 or 1, and let c_n be complex coefficients of modulus at most1 whose values have finite root-of-unity codes (or another certified rational evaluator). Put

`w_j(x)=x^j exp(-pi x^2)`

and

`J(c,T)= integral_{1/T}^infinity [|sum_{n>=1}c_n w_j(nu)| + |sum_{n>=1}mu(n)c_n w_j(nu)|] du/sqrt(u)`.

This is exactly `thetaTailIntegral`, because the source theta series contains the prefactor sqrt(u).

There is an explicitly bounded rational computation producing Jhat with

**`|Jhat-J(c,T)| < 1/8`.**

Consequently, for any rational R>=1, `|Jhat/R-J(c,T)/R|<1/8` as required by the normalized finite detector. The stronger absolute error avoids a circular precision choice involving the later continuation mesh.

## Fixed cutoffs and grid

Set

```
V = 16
N = 32 T^2
Delta = 1 / [2^24 T^3 (N+1)^4]
P = (16T-1) 2^24 T^2 (N+1)^4
u_l = 1/T + l Delta,  0<=l<P.
```

Then P is an integer, and `P Delta=16-1/T` exactly. Let

`S(u)=sum_{n=1}^N c_n w_j(nu)` and `S_mu(u)=sum_{n=1}^N mu(n)c_n w_j(nu)`.

The truncated integrand is `f(u)=(|S(u)|+|S_mu(u)|)/sqrt(u)`.

At every panel node compute a nonnegative rational fhat(u_l) with absolute error at most1/1024, using the fully bounded evaluator below. Define

`Jhat=Delta sum_{l=0}^{P-1} fhat(u_l)`.

All displayed cutoffs, loop bounds and denominators are primitive recursive in T and the finite coefficient code. They are deliberately far too large for practical numerical use.

## Error 1: the infinite u-tail

The reference Gaussian theta estimate gives

`|sum c_n w_j(nu)| <=3 exp(-u)/u`.

Thus the sum of the two integrands is at most `6 exp(-u)/u^(3/2)`, and for u>=16 it is at most `6 exp(-u)`. Therefore

`integral_16^infinity (...) du <=6 exp(-16)<6*2^(-16)<1/64`.

Alternatively the elementary envelope `|w_j(x)|<=3exp(-2x)` and its geometric series give an even smaller bound. This error bound is uniform in the coefficient sequence and its character modulus.

## Error 2: truncating n at N

Using `|w_j(x)|<=3exp(-2x)` and `exp(2u)-1>=2u`,

`sum_{n>N}|w_j(nu)| <=3exp(-2Nu)/(exp(2u)-1) <=(3/(2u))exp(-2Nu)`.

After the two coefficient sequences and the prefactor1/sqrt(u), the pointwise omitted integrand is at most

`3u^(-3/2) exp(-2Nu) <=3T^2 exp(-2N/T)`

on `[1/T,16]`. Its integral is at most

`48T^2 exp(-64T) <1/64`.

For a purely elementary verification of the last inequality, use e>2 and `T^2<=4^T` for integer T>=1; the left side is at most `48*2^(-62T)<=48*2^(-62)`.

The proposed weaker envelope `192T^2 exp(-64T)` is also safe.

## Error 3: finite quadrature

On `[1/T,16]`, the arguments x=nu lie in `[0,16N]`. The elementary bounds

`|w_j(x)|<=1`, `|w'_j(x)|<=1+8(16N)^2`

hold there. For j=0 use `|w'_0(x)|<=8x<=128N`; for j=1 use `|w'_1(x)|<=1+8x^2`. Both are bounded by the displayed common constant since N>=1.

Consequently

`|S|,|S_mu|<=N`

and each sum has derivative magnitude at most

`[N(N+1)/2]*(1+2048N^2)`.

The norm map is1-Lipschitz, so no differentiability of a norm at a zero is needed. The scalar prefactor u^(-1/2) has derivative magnitude at most T^2/2 and value at most T. Therefore f is Lipschitz with constant at most

`T^2 N + T N(N+1)(1+2048N^2) <=2049T^2(N+1)^4`.

Use the looser convenient constant

**`L_f=4100T^2(N+1)^4`.**

The left Riemann-sum error is bounded by `L_f*(16-1/T)*Delta/2`, and even after discarding the factor1/2 it is less than

`65600/(2^24 T) <1/128`.

## Error 4: evaluating finitely many integrand samples

The interval length is less than16, so nodewise error1/1024 contributes less than1/64 after multiplication by Delta and summing all P nodes.

Combining the four estimates gives

`|Jhat-J| <1/64+1/64+1/128+1/64 =7/128 <1/8`.

## A fully finite rational integrand evaluator

Set

```
p = 8192 T(N+1)
epsilon = 1/p
X = 16N
Qpi = 4p(X+1)(X^2+1)
Sexp = 4X^2+1.
```

At a given rational node u, approximate each c_n in complex modulus to epsilon, each real Gaussian weight w_j(nu) to epsilon, each of the two resulting complex-sum norms to epsilon, and the scalar u^(-1/2) to epsilon. The following paragraphs give bounded rational procedures for all of these operations.

Clamp every Gaussian-weight approximation into `[0,1]`, and clamp the approximation rhat of u^(-1/2) into `[0,T]`. Clamping preserves the stated error since the true values lie in those intervals.

For the two approximate sums Shat and Shat_mu, each term has error at most2epsilon, since the coefficient and weight errors are each epsilon, the true coefficient has modulus<=1, and the approximate weight lies in `[0,1]`. Thus each sum has modulus error at most2N epsilon. After approximating the two norms separately to epsilon, the error of their sum Ahat relative to `A=|S|+|S_mu|` is at most `(4N+2)epsilon`. Since A<=2N and rhat<=T,

`|rhat*Ahat-u^(-1/2)*A| <=[T(4N+2)+2N]epsilon <=8T(N+1)epsilon=1/1024`.

This is the required panel accuracy.

### Rational approximation to pi

Use the alternating Leibniz series

`pi=4 sum_{a>=0}(-1)^a/(2a+1)`.

With exactly `m_pi=4Qpi` terms, its error is at most `4/(2m_pi+1)<1/Qpi`. Clamp the resulting rational to `[3,4]`. This retains the error because `3<pi<4`.

This slow series is chosen solely because its remainder and primitive-recursive truncation length are transparent. A certified Machin-formula evaluator can replace it without altering the theorem.

### Rational Gaussian weights via argument reduction

For `x=nu` (so 0<=x<=X), form the exact rational `y=pihat*x^2`. Then `0<=y<Sexp`. Put `t=y/Sexp`, so `0<=t<=1`.

Let `ell(z)` be the binary length of a positive integer z, so `z<2^ell(z)`. Choose

`m_exp=ell(4p(X+1)Sexp)`.

Compute the rational polynomial

`a=sum_{r=0}^{m_exp}(-t)^r/r!`

and clamp a to `[0,1]`. The alternating-series remainder on `[0,1]` is at most `1/(m_exp+1)!<=2^(-m_exp)`. Hence

`|a^Sexp-exp(-y)| <=Sexp*2^(-m_exp) <=1/[4p(X+1)]`.

Here the power-error bound is the finite algebraic identity for a^S-b^S when a,b belong to `[0,1]`.

The pi approximation contributes at most

`x^2/Qpi <=1/[4p(X+1)]`

because exp(-z) is1-Lipschitz for real z>=0. Thus `a^Sexp` approximates `exp(-pi*x^2)` with error at most `1/[2p(X+1)]`. Multiply by x^j and clamp to `[0,1]`. The resulting weight error is less than1/p.

No unbounded convergence test occurs: m_pi, m_exp and Sexp are fixed integer functions of T and N.

### Root-of-unity coefficients

A finite character value is either zero or has a code `exp(2pi i a/r)` with integers r>=1 and 0<=a<r. Multiplication by a Jacobi or Mobius sign is exact. The primitive inducing character, if needed, is obtained by bounded search over divisors of the original modulus and finite residue tables; that algebraic construction is separate from numerical evaluation.

Set `thetahat=2*pihat*a/r`, an exact rational in `[0,8]`. Its angular error is at most `2/Qpi<1/(8p)`.

Choose the even integer

`n_trig=512+2ell(16p)`.

Evaluate the usual sin and cos Taylor polynomials through degree n_trig-1 at thetahat, and clamp each coordinate to `[-1,1]`. The real-variable Taylor remainder is at most `8^n_trig/n_trig!`. Since n_trig is even and at least512,

`8^n_trig/n_trig! <=(128/n_trig)^(n_trig/2) <=2^(-n_trig)<1/(8p)`.

The argument error adds at most1/(8p) per coordinate because sin and cos are1-Lipschitz. Hence each coordinate error is below1/(4p), and the complex-modulus error is below1/p.

This uses only rational additions, multiplications, divisions, factorials, powers, and the bounded loops whose lengths were explicitly given. The analytical correctness of the Taylor remainder and character-phase interpretation must become certified PRA lemmas; the algorithm itself has no real-valued branch.

### Square roots and complex norms

For the norm of an approximate complex sum zhat, perform rational bisection on `sqrt(Re(zhat)^2+Im(zhat)^2)` in `[0,2N+2]`. The coefficient coordinate clamps imply each approximate coefficient has modulus below2, while weights are in `[0,1]`, so this interval is valid. At each step compare the squared rational midpoint with the exact rational squared modulus. After `ell((2N+2)p)+1` steps the interval length is below1/p; choose either endpoint or its midpoint.

For u^(-1/2), bisect `sqrt(1/u)` in `[0,T]` for `ell(Tp)+1` steps. Every comparison is a comparison of rationals with positive denominators, implemented by cross multiplication of natural integers.

These bisections do not divide by a small approximate square root. They have fixed precision-dependent step counts.

## Formalization boundary

The rational program and its loop bounds are primitive recursive. A PRA implementation can store its finite arithmetic trace and verify every comparison and recurrence. Its uniform mathematical correctness still requires explicit derivations of the Gaussian envelope, finite-tail bounds, periodic/character phase interpretation, Taylor remainder inequalities, and quadrature transfer. The ordinary analytic proof here identifies exactly the bounded statements to formalize; it does not replace them with an appeal to standard-model truth.

The detector construction is independent of the continuation mesh, precision and stage. Its own grid is an internal, fixed certificate grid computed from T. A later rational L-table test may omit J from its runtime predicate while using this finite J detector in the proof of search success.

