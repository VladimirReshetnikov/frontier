> Review provenance: this review was performed by an assistant workstream separate from the proof author. It records the proof-development audit; the lead workstream subsequently read the final manuscript. It is not an external referee report.

# Independent adversarial audit of the near-critical tail theorem

Review process: separate assistant workstream. Scope: the complex-analytic uniqueness mechanism, the prime-power product counterexample, and translation to Dirichlet-zero convolutions. This is an independent mathematical check, not a Lean verification.

## Verdict

I found no fatal gap in the proposed k>1 injectivity / k<=1 noninjectivity transition. Both mechanisms can be made rigorous using the estimates below. The main scope restriction is that the finite character family must consist of pairwise distinct **primitive** Dirichlet characters, or more generally induce distinct characters on a common unit group. Imprimitive duplicates are not separated by the prime progression rows and require additional arguments.

## 1. Upper bound: measure tails give the required growth

Let A=pi/2 and assume M=integral exp(A|u|-C|u|/log^k(e+|u|)) d|nu| < infinity. The Fourier transform F(z)=integral exp(-izu)dnu is holomorphic on |Im z|<A. For delta>0,

|F(x+iy)| <= M exp(sup_{t>=0} t(C/log^k(e+t)-delta)), |y|<=A-delta.

The supremum is bounded by C1 exp(C2 delta^(-1/k)) for small delta: split at log(e+t)=(2C/delta)^(1/k); above that point the exponent is nonpositive, while below it t is at most that exponential. Consequently log M_delta(F)<=C1 exp(C2 delta^(-1/k)). Constants may depend on C,k and the measure norm.

All moments of nu are finite, so F and its real-axis derivatives are bounded. Thus F is a legitimate smooth multiplier of tempered distributions, and the explicit-formula atom extraction is justified.

## 2. Upper bound: the half-plane map

Choose 0<r<min(1,k-1), K=e^2, and

phi(w)=1+w+w/[Log(K+w)]^r, Re w>0.

All logarithms and powers are principal. For Im w>0 write theta=arg w, theta0=arg(K+w), L=Log(K+w). Then 0<arg L<=theta0/log|K+w|<=theta/2, since Re L>=2. Hence 0<arg(w/L^r)<theta<pi/2. The same argument by conjugation holds below the real axis. In particular Re phi>=1, so phi maps the right half-plane strictly into itself and is uniformly separated from its boundary on bounded sets. The additive 1 is necessary to avoid uncontrolled F(Log w) growth as w approaches zero.

For R=|w| large, |phi(w)|<=1+2R. If Re w>=R/2 the angular separation is bounded below by a constant. Otherwise |arg(K+w)| is bounded away from zero, so arg L is bounded below by c/log R and |L|^(-r) is bounded below by c/log^r R. The rotated term w/L^r has real part at least cR/log^(r+1)R. Therefore

pi/2-|arg phi(w)| >= c/log^(r+1)R.

For H(w)=F(Log w),

log |H(phi(w))| <= exp(C (log R)^((r+1)/k))=R^{o(1)}.

As (r+1)/k<1, multiplication by exp(-w^b), for any fixed 0<b<1, produces a bounded holomorphic function on the right half-plane: Re(w^b)>=cos(b pi/2)R^b. Bounded sets cause no problem because Re phi>=1.

On positive reals, phi'(x)=1+L^(-r)-r x/((K+x)L^(r+1))>0 and phi(0)=1. For every prime p>=2 there is exactly one xp>0 with phi(xp)=p; xp/p->1. If F vanishes at log p for primes in a fixed reduced residue class, the resulting bounded holomorphic function has zeros xp, violating the half-plane Blaschke condition because sum 1/p diverges in that progression. It must vanish identically. Since phi is nonconstant, its image is open, so this forces F itself to vanish identically.

## 3. Counterexample product

Let S={1} union {p^m:p prime,m>=1}, with each integer included only once, and

P(w)=prod_{n in S}(1-w^2/n^2).

The product converges locally uniformly because sum n^(-2)<infinity. It is an even entire function with real coefficients. The prime-power counting bound N(t)<=C t/log(2+t), obtainable from Chebyshev's prime bound plus the elementary prime-power tail, gives

log M_P(R) <= sum_n log(1+R^2/n^2) <= C R/log(2+R)

for R large. A direct proof integrates the counting function against 2R^2/[t(t^2+R^2)] and splits at R (with t<=sqrt R handled separately). This bound does not need PNT or GRH.

Fix B>A and a>0, and define

F(z)=exp(-a cosh(z) Log(z^2+B^2)) P(exp z) P(exp(-z)).

The principal logarithm is analytic on |Im z|<B: z^2+B^2 cannot lie on the nonpositive real axis there. F is analytic on a neighborhood of the required strip, even, real on the real axis, not identically zero, and F(0)=0. It vanishes at every z=+/-log(p^m).

## 4. Counterexample strip estimate

Put z=x+iy, t=|x|. Uniformly for |y|<=A,

Re Log(z^2+B^2)=2log t+O(t^-2),
Im Log(z^2+B^2)=2y/x+O(t^-3).

Combining this with cosh z gives, for |y|<=A-delta,

Re(cosh z Log(z^2+B^2)) >= c e^t delta log t - C e^t/t.

The second term has the adverse sign and must be retained. The root's proposed estimate correctly retains it. The product bound then gives

log |F(x+iy)| <= e^t[-c_a delta log t+C_a/t]

for t sufficiently large (plus a harmless fixed additive constant). Choose

X_delta=D/[delta log(1/delta)]

with D sufficiently large. Beyond X_delta the right side is at most -c'_a delta e^t log t, so its integral is bounded. On the central interval its maximum is at most C exp(X_delta). Consequently

log integral_R |F(x+iy)|dx <= C1 exp(C2/[delta log(1/delta)]).

This estimate is uniform on the indicated closed substrip. The same bound proves that the vertical sides of contour-shifting rectangles tend to zero.

## 5. Fourier inversion and the required weighted tails

Define f(u)=(1/(2pi)) integral_R F(x)exp(ixu)dx. The real-axis decay of F is stronger than every exponential, so f is smooth; F even and real makes f real and even. Fourier inversion gives integral f=F(0)=0, and f is not zero.

Shift to y=sign(u)(A-delta). Then

log |f(u)| <= -A|u|+delta|u|+C1 exp(C2/[delta log(1/delta)]).

For large u put delta=D0/[log|u| loglog|u|], with D0 sufficiently large. Since

1/[delta log(1/delta)] = (log|u|/D0)(1+o(1)),

the last term is at most |u|^(1/2) after enlarging D0. Thus

|f(u)| <= exp(-A|u|+C3 |u|/[log|u| loglog|u|])

outside a fixed compact interval. This proves the desired weighted integrability for EVERY C0>0 at k=1, and therefore for all k<=1. One fixed f works for every positive C0 at k=1. Polynomial factors needed for derivatives can also be absorbed into the estimate.

## 6. Positive smooth counterexamples

A smooth positive envelope g with g>=2|f| and the same tail class exists explicitly, by smoothing the function exp(-A|u|+D|u|/[log|u|loglog|u|]) near zero and choosing D>C3 and a sufficiently large global multiplicative constant. Normalize g to integral one and scale f by a small nonzero epsilon. Then g and g+epsilon f are distinct, everywhere positive smooth probability densities in every k=1,C0>0 class.

For conjugate quartic characters modulo 5, chi and bar chi have the same conductor and parity (both odd). In the difference of their zero-measure explicit formulas, the conductor and archimedean terms cancel. The remaining Fourier distribution is supported on +/-log(p^m), where F vanishes. Thus (Z_chi-Z_barchi)*f=0. The two positive tuples

(g+epsilon f,g) and (g,g+epsilon f)

therefore yield identical mixtures while being distinct. They have unit mass in each channel. Exponential tails and O(T log T) zero counting ensure these convolutions are well-defined, locally absolutely convergent, and smooth.

## 7. Hazards to prevent in the final write-up

* Specify finite, pairwise distinct primitive characters; do not claim arbitrary imprimitive families without new work.
* State GRH as the input placing the zero ordinates on the real axis; the strip-function and prime-product lemmas themselves are unconditional.
* The upper result concerns finite weighted integral, not necessarily a uniform fixed bound on that integral.
* Keep the adverse +C e^t/t term in the damping estimate; dropping it would falsely give a stronger result.
* Use the additive 1 in phi to control w near zero.
* Distinguish |F| from log|F| in growth bounds: log I_delta is single-exponential in 1/[delta log(1/delta)], while I_delta is double-exponential.
* The P product is over distinct prime powers; repeated representations do not change vanishing but needlessly alter constants.
* The positive counterexamples need the equal conductor/parity pair so the smooth explicit-formula terms cancel. Killing prime atoms alone does not produce a one-channel convolution kernel.
* Do not infer that the same counterexample has a true A-exponential moment: the theorem precisely concerns failure below that endpoint.

## 8. Audit of the sharper second-log constant (29 November 2026)

Independently read the final draft's Transform and boundary growth lemma, the entire finer-map subsection, Boundary-line integrals, and Inverse transforms. No fatal gap or incorrect constant was found in the strict inequalities C<A and C>A. The equality C=A is correctly left open.

For the upper bound, let K=exp(e^2) and Psi(w)=1+w/LogLog(K+w). Both logarithms are analytic in the right half-plane. The denominator has positive real part and argument strictly between 0 and arg(w) for arg(w)>0. Thus the quotient has positive real part; the additive 1 controls bounded w and w approaching zero. Uniformly for w=R exp(i theta), |theta|<=A,

arg LogLog(K+w) = theta/(log R loglog R) + o(1/(log R loglog R)).

The lower bound A-theta+theta/(log R loglog R) has its minimum at theta=A. Consequently the angular gap is at least (A-o(1))/(log R loglog R). The transform-growth estimate for every epsilon implies limsup [delta log(1/delta) loglog^+ M_delta] <= C, hence log^+|F(Log Psi(w))| <= R^(C/A+o(1)). Choosing b strictly between C/A and 1 justifies damping by exp(-w^b). The positive real map is strictly increasing and its inverse satisfies x_p~p loglog p. The progression prime number theorem gives divergence of sum 1/(p loglog p), with partial sums asymptotic to logloglog X/phi(Q). This is exactly the needed Blaschke contradiction.

For the lower bound, the expansion

Re(cosh(t+iy) Log((t+iy)^2+B^2))
 = exp(t) [cos(y) log t - y sin(y)/t + O(t^(-2))]

is uniform for |y|<=A. Its adverse boundary coefficient is at most A. The product contributes B1 exp(t)/t with B1 independent of the damping parameter a. Thus the transition point X_delta can have leading constant arbitrarily close above A+B1/a. With D0>A+B1/a, the bound log^+ I_delta <= exp(D0/(delta log(1/delta))) follows by splitting at X_delta=D''/(delta log(1/delta)), where A+B1/a<D''<D0. The far tail is uniformly dominated by exp(-exp(t/2)); the compact remainder contributes log I_delta=O_a(exp(X_delta)).

For any desired D>A choose a so large that A+B1/a<D, then A+B1/a<D0<D1<D. The contour choice delta=D1/(log u loglog u) makes the logarithm of the boundary integral at most u^(D0/D1+o(1)), which is negligible relative to u/(log u loglog u). The resulting bound exp(-Au+D u/(ell1(u)ell2(u))) is justified with the advertised constant D. Fixed polynomial multipliers add only O(log t) to the logarithmic majorant, so they preserve the strict constant choice and permit any finite number of vanishing ordinary moments.

The explicit smooth envelope sqrt(f(u)^2+exp(-2u^2)) is positive, smooth at every finite u, integrable, and bounded by |f(u)|+exp(-u^2). Its normalized perturbations therefore have the stated weighted integrability. No additional endpoint or uniform-reconstruction conclusion follows from these estimates.
