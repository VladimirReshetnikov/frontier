# Independent proof review: bounded-degree evaluation universality

Reviewed on 28 November 2026 (America/Los_Angeles), against ProveIt commit
`f35a6fac9d9d96f4bf929dbf7569bc0c8dd96278`.

## Conclusion

The proposed theorem is mathematically supported by the arguments below. No
unresolved mathematical gap was found in the all-prime-power, fixed-degree
version. The essential external theorem is the polynomial bound for partition
rank in terms of analytic rank. The essential repository mechanism is the
subspace inclusion / Möbius inversion argument in
`Article/sections/cmp.tex`, Theorem `spn:thm:relation-criterion`.

The extension must use a nonvanishing-probability condition in place of the
repository theorem's absolute Fourier gap. Constants and trace-zero polynomial
functions can have Fourier coefficient of modulus one, so the original
criterion cannot be invoked verbatim.

This is an independent mathematical review of the proof, not a Lean proof and
not a certification of novelty or of every claim in the source repository.

## 1. Precise statement reviewed

Fix a finite field F_q, an integer d >= 2, a positive real delta, and an integer u.
Let P_{m,d} be the F_q vector space of reduced polynomial functions in m
variables: individual exponents are less than q and total degree is at most d.
Let E_m be any subspace of P_{m,d} with dimension D_m >= delta m^d. At
t_m = D_m + u independent uniform points of F_q^m, evaluate every member of
E_m, and let K_m be the kernel. Then the distribution of K_m, on the set of
all F_q subspaces of E_m, has total variation distance tending to zero from
the kernel distribution of a uniform t_m by D_m matrix.

The convergence is uniform over E_m of the specified dimension. The field,
degree, delta and offset are fixed. This does not assert a uniform theorem for
growing degree or field size.

## 2. Every nonzero reduced polynomial has a fixed nonvanishing mass

For a nonzero reduced polynomial f of total degree at most d,

    Pr(f(x) != 0) >= q^(-d).

Proof: If f is constant the assertion is immediate. Otherwise select a variable
with highest exponent a >= 1 and write f as a polynomial in that variable.
Its leading coefficient g is a nonzero reduced polynomial in one fewer
variable of degree at most d-a. By induction g is nonzero on a proportion at
least q^{-(d-a)}. On each such fiber, f is a nonzero univariate polynomial of
degree a < q and hence is nonzero at at least q-a values. Since
(q-a)/q >= q^{-a}, multiplication proves the claim.

Consequently every nonzero subspace W of E_m has common-zero probability at
most theta = 1-q^{-d} < 1, because it contains a nonzero f. The inequality is
intentionally crude but uniform and sufficient.

## 3. Biased polynomial functions form a subexponential set

Write q=p^a and use psi(z)=exp(2 pi i Tr_{F_q/F_p}(z)/p). Put

    beta(f) = E_x psi(f(x)),
    B_m = {f in E_m : |beta(f)| >= D_m^(-2)} union {0}.

Identify F_q^m with F_p^{am}. The trace of f is an F_p-valued polynomial
function of degree at most d in these coordinates. Its d-fold additive
derivative T_f is an F_p multilinear d-tensor, independent of the base point.
Iterated Cauchy--Schwarz / Gowers norm monotonicity gives

    bias(T_f) >= |beta(f)|^(2^d).

Tensor bias is nonnegative: average first over the last argument; this is the
indicator that the resulting linear functional is zero. Thus if f is in B_m,
its analytic rank is at most 2^{d+1} log_p D_m. By the Milićević / Janzer
theorem, its partition rank is at most R_m=O_d((1+log D_m)^{C_d}) for a
constant C_d depending only on d.

The number of tensors of partition rank at most R_m is at most

    ((2^{d-1}-1) p^{2(am)^{d-1}})^{ceil(R_m)}.

Indeed, pad with zero summands to a fixed number of summands; for each summand
select a nontrivial bipartition. A factor on k arguments has (am)^k
coefficients, and the other has (am)^{d-k}; their sum is at most
2(am)^{d-1}. This is a direct tensor count. Counting arbitrary functional
representations with an arbitrary outer map would not give the required
estimate.

It remains to bound the fibers of f -> T_f. For distinct original coordinate
indices i_1,...,i_d and z in F_q,

    T_f(z e_{i_1}, e_{i_2}, ..., e_{i_d}) = Tr(c_I z),

where c_I is the coefficient of X_{i_1}...X_{i_d}. Every monomial involving
fewer than d distinct original variables is killed by one of the differences.
Nondegeneracy of the trace pairing therefore recovers every squarefree
degree-d coefficient from T_f, in every characteristic. All other monomials
have support at most d-1; their number is O_{q,d}(m^{d-1}). The fiber size is
therefore at most q^{O_{q,d}(m^{d-1})}. This argument does not divide by d!,
and so remains valid when the characteristic is at most d.

Combining the count and the fiber bound,

    |B_m| <= q^{O_{q,d}(m^{d-1} (1+log D_m)^{C_d})} = q^{o(D_m)}.

The estimate is uniform over E_m. Outside B_m the Fourier coefficient is less
than D_m^{-2} = o(D_m^{-1}).

## 4. Modified subspace inclusion argument

Fix s. For an s-dimensional subspace S of E_m, let

    p(S) = Pr(f(x)=0 for every f in S),
    W = span_Fq(S intersect B_m),   r = dim W.

Orthogonality gives p(S)=q^{-s} sum_{f in S} beta(f). If r=0, every nonzero
member of S is outside B_m, so

    p(S) = q^{-s}(1+O_s(D_m^{-2})).

For r >= 1, every member of S outside W is outside B_m. Crucially, keep the
Fourier sum over W intact instead of bounding its summands absolutely:

    sum_{f in W} beta(f) = q^r Pr(all members of W vanish) <= q^r theta.

Therefore p(S) <= q^{r-s}(theta+O_s(D_m^{-2})). Choosing a basis of W from
B_m and extending it to a basis of S bounds the number of such S by

    |B_m|^r q^{(s-r)D_m} = q^{(s-r)D_m+o(D_m)}.

At t=D_m+u, their total inclusion probability is at most

    q^{(s-r)D_m+o(D_m)} q^{(r-s)(D_m+u)}
      (theta+O_s(D_m^{-2}))^{D_m+u} = o(1).

Their total comparison inclusion probability q^{-st} is also o(1). Good
subspaces contribute o(1) after summation, because
[D_m choose s]_q q^{-s(D_m+u)} remains bounded. Hence

    Delta_{m,s} := sum_{dim S=s} |Pr(S <= K_m)-q^{-st}| -> 0

for every fixed s. This also establishes convergence of every fixed Gaussian
binomial kernel moment.

## 5. Full positioned kernel distribution, not merely dimension

For fixed k and a k-space T, truncate Möbius inversion on the subspace lattice
after L terms. Its j-th Möbius coefficient is
mu_j=(-1)^j q^{j(j-1)/2}. The exact partial Gaussian-binomial identity gives
one sign to the truncation error for every T. Summing its absolute value over
all k-spaces yields the upper bound

    q^{L(L+1)/2} [k+L+1 choose k]_q
      E [dim K_m choose k+L+1]_q.

For fixed k,L its limit is bounded by q^{-L^2/2+O_{q,k,u}(L)}. The same holds
for the uniform model. The difference between the two truncated inversions is
at most

    sum_{j=0}^L |mu_j| [k+j choose k]_q Delta_{m,k+j},

which tends to zero. First let m tend to infinity, then L tend to infinity.
This proves total variation convergence restricted to each fixed dimension.
The first moment implies E q^{dim K_m} -> 1+q^{-u}, giving tightness and hence
total variation convergence on the entire varying subspace set.

The order of limits matters. Fixed-moment convergence without this explicit
subspace inversion would not by itself establish the positioned-kernel claim.

## 6. Checked nullity formula

Let gamma_j=product_{i=1}^j(1-q^{-i}) and gamma_0=1. For a uniform
(D+u) by D matrix, with k >= max(0,-u),

    Pr(nullity=k) = q^{-k(k+u)} gamma_D gamma_{D+u}
                   / (gamma_k gamma_{k+u} gamma_{D-k}).

Thus the limiting mass is

    pi_u(k) = q^{-k(k+u)} gamma_infinity / (gamma_k gamma_{k+u}).

This has support k >= max(0,-u), not all nonnegative k when u<0. The
probability of the largest possible rank tends to gamma_infinity/gamma_|u|.
For u>=0 this is the injectivity probability. For u<0 injectivity is
impossible; the assertion is full row rank instead.

## 7. Code model checks

An iid m by N generator matrix has full row rank with probability
1-O_q(q^{m-N}). Conditional on full row rank its row space is uniform among
m-dimensional codes in F_q^N. If N is asymptotic to a positive multiple of
m^d with d>=2, conditioning has total variation cost o(1).

The d-th Schur power uses the polynomial FUNCTION space

    H^fun_{q,d} = span {X^alpha : 0<=alpha_i<q,
                         1<=|alpha|<=d, |alpha|=d mod(q-1)}.

Each positive exponent is reduced to 1,...,q-1, preserving total degree modulo
q-1. Conversely every displayed monomial lifts to total degree d by adding a
multiple of q-1 to a positive exponent. Hence this is exactly the space
evaluated by products of d linear forms. Its dimension, not the unrestricted
formal homogeneous dimension, is the correct threshold.

For q>d the dimension is binomial(m+d-1,d). For q=2 it is
sum_{j=1}^d binomial(m,j). In all cases it is m^d/d!+O_{q,d}(m^{d-1}).

A systematic generator [I_m | A] has m deterministic evaluation points e_i.
Its relation kernel lies in E_m^0={f in H^fun_{q,d}:f(e_i)=0 for every i},
which has codimension m. At N=D+u the random part has D-m+u observations on
this D-m dimensional space. The same nullity law follows, but the full kernel
comparison is inside E_m^0. Comparing it to a uniform kernel in the entire
H^fun_{q,d} would be false.

## 8. Source and novelty boundaries

Repository source:
https://github.com/VladimirReshetnikov/ProveIt/blob/f35a6fac9d9d96f4bf929dbf7569bc0c8dd96278/Analysis/GeneralizedRiemannHypothesis/Article/sections/cmp.tex

External partition-rank input:
Luka Milicevic, Polynomial bound for partition rank in terms of analytic rank,
https://arxiv.org/abs/1902.09830 . The abstract explicitly states constants C,D
depending only on tensor order and bound prank <= C(arank^D+1). Independently:
Oliver Janzer, Discrete Analysis 2020:7,
https://doi.org/10.19086/da.12935 .

Relevant prior research, not displaced by the present theorem:

- Emmanuel Abbe, Amir Shpilka, Avi Wigderson, Reed-Muller Codes for Random
  Erasures and Errors, IEEE Transactions on Information Theory 61 (2015),
  5229-5252, https://arxiv.org/abs/1411.4590 . This explicitly studies ranks
  of random evaluation submatrices and capacity questions.
- Paul Beame, Shayan Oveis Gharan, Xin Yang, On the Bias of Reed-Muller Codes
  over Odd Prime Fields, https://arxiv.org/abs/1806.06973 . This supplies
  strong bias-tail results for random bounded-degree polynomials and relates
  them to evaluation matrix ranks.
- Jason Fulman and Larry Goldstein, Stein's method and the rank distribution
  of random matrices over finite fields, https://arxiv.org/abs/1211.0504 .
  The independent-matrix nullity law is classical.

Targeted searches for Reed-Muller rank distributions, nullity, bounded
overhead, random Veronese matrices and random polynomial evaluation kernels
did not locate this exact all-prime-power bounded-offset positioned-kernel
statement. This is a limited search result, not a proof of global novelty.
The candidate contribution is the transfer to all fixed degrees/fields and
arbitrary large polynomial subspaces with the entire kernel retained. It is
not a new proof of the classical uniform-matrix distribution, and no named
open conjecture has been identified as settled.
