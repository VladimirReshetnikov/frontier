# Modular crossing ranks and the two-cut obstruction

The compiler below gives exact factorizations over a prime field.
The [rank obstruction in the paper](../report.pdf) shows that the
combined index length cannot improve the logarithmic power in this
method with polynomially many pieces. The signed reconstruction
argument applies independently of that obstruction.

## 1. Pinned sources

The Anthropic source is `anthropics/formal-math`, pull request 31, head
`1a6eee293b9e00cb432eef6018a21f523623a9af`, file `eth/paper.pdf`:

https://github.com/anthropics/formal-math/blob/1a6eee293b9e00cb432eef6018a21f523623a9af/eth/paper.pdf

Its Appendix A, Definition 7 and Theorem A, is the effective crossing-piece
interface and the recurrence converting its parameter rho to a logarithmic
denominator power. Appendix B, equations (53)-(56), defines the pieces and
their two factorizations. Those factorizations have a combined bit count
at most `2 sqrt(2) lambda + O(log lambda)`, i.e. `rho = 1/sqrt(2)`.

The ProveIt review snapshot is
`73dfb5e5ab6e91bd7375e5b97ef85d7e1cc8e81d`, including its nine incoming
archives. The earlier packet
`Computability/SubexponentialSAT/Research/3sat_round2_refinement/research_alternate/heisenberg_entropy_barrier.md`
already rules out several attempts to obtain smaller graded spaces while
keeping the same Heisenberg relations/current. The present obstruction applies to the actual ranks
of the resulting pieces, even if those ranks fall below the dimensions
of the given factorizations.

The OpenAI packet-budget comparison below uses the vendored source at
`openai/math@7ef5c0cc5ca4b0e072b7a050fca09ab24bc6fa3a` and the sharper
packing interfaces reviewed in ProveIt. The relevant source files are
`build/quantitative-contraction.tex` and `build/quantitative-reduction.tex`
under the October 25 preprint directory.

## 2. Finite-field compilation lemma

Let `lambda >= 1`, `N = 2^lambda`, and let `I_lambda` contain polynomially
many indices. Suppose integer arrays

    A_i : {0,...,N-1}^4 -> Z

satisfy

    sum_i A_i(x,y,u,v) = d_lambda [x=v][y=u].                 (1)

Suppose the arrays have integer entries of polynomial bit length in
lambda and their entries are computable in `2^{O(lambda)}` bit operations.
All hidden constants here are independent of lambda. The Anthropic
Appendix B pieces satisfy these hypotheses, with `d_lambda = h!` and
`h = O(lambda^2)`.

For a prime `p` not dividing `d_lambda`, define the two flattenings over
`F_p` by

    R_i[(x,y),(u,v)] = A_i(x,y,u,v) mod p,
    C_i[(x,u),(y,v)] = A_i(x,y,u,v) mod p.

Let their ranks be `r_i(p)` and `c_i(p)`. Then the piece has both exact
factorizations modulo p through respectively

    b_i^row(p) = ceil(log_2(max(1,r_i(p)))),
    b_i^col(p) = ceil(log_2(max(1,c_i(p))))                   (2)

Boolean bits. The two factorizations can be constructed and verified in
`2^{O(lambda)} poly(log p)` bit operations and at most that much space.
Every scalar in a compiled factor is represented by an integer in
`{0,...,p-1}`.

### Proof

Each flattening has order `D = N^2`. Compute its row-reduced echelon form
over `F_p`, with rank `r`. Let `J` be the pivot columns. Let `U` consist of
the original matrix's columns in `J`, and let `V` consist of the `r`
nonzero rows of the reduced echelon form. Then `M = U V`. Indeed, the
pivot columns of `V` form the identity, and row reduction preserves all
linear relations among the columns. Thus every column of `M` is the
linear combination of its pivot columns whose coefficients occur in the
corresponding column of `V`. This also proves that `U` has independent
columns, so the inner dimension is the exact rank, not merely an upper
bound.

Pad `U,V` with zero terms to the next power of two in their inner
dimension. A Boolean index of the length in (2) then selects a summand.
If `r=0`, use one identically zero summand and zero index bits. Applying
the construction to both flattenings proves the two factorizations.

Elimination takes `O(D^3) = O(2^{6 lambda})` field operations and stores
`O(D^2)` field elements. Multiplication, division by a nonzero element,
and addition in `F_p` have bit complexity polynomial in `log p` using
elementary integer algorithms. Generating `D^2` entries from the supplied
entry routine takes `2^{O(lambda)} poly(log p)` bit operations as well.
Multiplying the factors back verifies the factorization within the same
bound. Reduction modulo p preserves (1), and the hypothesis on
`d_lambda` permits its normalization. This proves the lemma.

### Coefficient heights in rational elimination

A generic rational rank factorization is usually bounded by determinants
of minors of order as large as `D`. If the original entries have `B` bits,
Hadamard's bound gives a determinant-bit bound

    O(D(B + log D)) = 2^{O(lambda)}.

This is an upper bound, not a statement that every factorization must
have that height. It nevertheless does not give the *polynomial* bit
bound in lambda required by Definition 7. A proof using rational
factorization must supply an additional height argument. The modular
compiler needs no such argument: factor coefficients always have at
most `ceil(log_2 p)` bits.

### Space accounting

The compiler stores exponentially many field entries in lambda. It is
not a polynomial-space routine in lambda, and this note makes no
polynomial-space SAT claim. A time-space optimization may stream or
recompute some tables, but that would require its own analysis.

## 3. A uniform lower bound for every good prime

Fix a field and a nonzero normalizer. Let m denote the number of pieces.
The row and column ranks of the i-th piece are r_i and c_i. Then

    sum_i sqrt(r_i c_i) >= 2^(sqrt(2) lambda),              (3)
    max_i r_i c_i >= 2^(2 sqrt(2) lambda) / m^2.              (4)

Divide the pieces by the normalizer. Take the h-th tensor power of
the sum and group its words by the cheaper of their two cuts, assigning
ties to the row group. The row rank of the first group and column rank
of the other are both bounded above by the h-th power of the sum in (3).
Indeed, ranks multiply on each word, and its smaller rank is bounded
by their geometric mean. These two groups sum to the crossing on
2^(h lambda) labels. The [sharp common crossing exponent](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/hilbert.tex)
forces (3) by taking h-th roots and sending h to infinity at fixed
field and fixed lambda. The maximum bounds the average, proving (4).
See also [Study 18, Theorem 6.1](../../../../counting/sat/subexponential_sat/subexponential_sat.pdf).

Consequently the combined lengths in (2) cannot all be bounded by
4 rho lambda + O(log lambda) for fixed rho below 1/sqrt(2) and
polynomial m. The concrete product target 2^((8/3) lambda) times
polynomial factors would require at least 2^((sqrt(2) - 4/3) lambda)
pieces up to polynomial factors. This applies separately to every
prime for which the normalizer is invertible, and also over the rationals.

### The signed-integer bridge required by Appendix D

The arbitrary-density reduction in Appendix D cannot simply be executed
in an odd-prime field. Its truncated parity expansion (Lemma 12,
equations (64)-(65)) is valid modulo powers of two. The correct interface
is to compute each requested *integer* network/clique value exactly using
modular contractions and signed CRT, then retain the original outer
reductions modulo `2^beta` or `2^(n+1)` and the exact rational potential
comparisons. This is exactly the integer-value interface in (57) and
Appendix D, Step 4. A product exceeding only `2^n` is not in general
enough for these intermediate signed values.

An explicit height bound is elementary. For a closed Boolean network
with D wire bits and vertex entries satisfying `|W_v| < 2^(B_v)`, its
integer contraction Z satisfies

    |Z| <= 2^E,       E = D + sum_v B_v.                    (3a)

There are `2^D` summands and each is a product bounded in absolute value
by `2^(sum_v B_v)`. Hence a CRT modulus greater than `2^(E+1)` recovers Z
uniquely by taking the signed representative in `(-P/2,P/2]`. In a
`(K,lambda)` clique with a uniform table bound B one may use

    E = binom(K,2) lambda + K B.                           (3b)

For the cliques requested in Appendix D Step 4, the source supplies
`L <= gP+1` and `B' = ceil(2gP/K) + g^2 B`, all polynomial in n.
Thus `E = binom(K,2)L + K B'` is explicitly polynomial. It suffices to
reconstruct each such requested value; intermediate contractions inside
its modular algorithm need not be reconstructed or bounded individually.

The reconstruction-family requirement is essential. More explicitly, for
an input-size parameter S at least the encoding length and n+2, where n
is the number of declared variables, assume the construction provides
polynomial caps `Lambda(S)` and `H(S)` on every lambda and every h reached
by the recursion, and a polynomial cap `E_max(S)` on (3a) or (3b) for the
integer network values requested by the outer reduction. Supply, in
polynomial time, a list `P_S` such that:

1. Its primes are distinct and exceed `H(S)`, so every `h!` is invertible.
2. Its length is polynomial in S and each prime is at most a fixed power
   of S; hence `log p = O(log S)`.
3. `product_{p in P_S} p > 2^(E_max(S)+1)`.

Standard prime-counting estimates supply enough
such primes, and deterministic trial division constructs them with
polynomial overhead. One can conservatively take `E_max(S)+2` primes,
since their product exceeds `2^(E_max(S)+1)`. A smaller list only
improves overhead.

This is a uniform theorem requirement, not a proposal to verify every
lambda up to `Lambda(S)` by exhaustive preprocessing. Such preprocessing
could itself exceed the desired time. In an actual run, only the pieces
needed by that run are compiled, exactly as the source's entry-routine
costs are charged.

The rank obstruction does not prevent exact modular computation.
Use the residues from all prime runs to recover each requested integer
clique value by signed CRT before performing the original two-adic reductions. The smaller
modulus bound 2^n suffices only when the value is already a nonnegative
count of assignments. No new denominator power follows.

## 4. Straightforward hybrid composition still cancels

This lemma is about displayed certificates, not algorithmic lower bounds.
Suppose an OpenAI packet step on M wires, with root budget s, uses r
groups and u retained valuation levels, with

    u log_2 r <= B log_2 s                                  (5)

for a positive fixed B. This summarizes the range restriction from the
label-array budget; including stricter padding or degree conditions can
only shrink the admissible range. Suppose the mode-bit certificate is

    S_cert = A M / sqrt(u),                                 (6)

for fixed A > 0. The *available* Anthropic clique coefficient has

    e(r) >= a / sqrt(log_2 r)                               (7)

on its admissible clique-size sequence, for a fixed a > 0. Its own
recurrence gives both upper and lower comparisons of this order.
Multiplying the two existing certificates yields

    e(r) S_cert
      >= a A M / sqrt(u log_2 r)
      >= (a A/sqrt(B)) M/sqrt(log_2 s).                      (8)

The proof is direct substitution of (5)-(7). It is uniform in r, even
when r grows with s. A different admissible r at each later recursive
depth does not remove the root contribution. Query-oracle and padding
costs are additional nonnegative terms.

Equation (8) does **not** lower-bound the runtime of the actual methods.
It states that optimizing the product of these existing bound functions
cannot establish a smaller logarithmic order. A successful hybrid has to
invalidate at least one of the premises describing that product, for
example through joint processing across stages, a smaller actual mode
representation or another contraction interface.

## 5. Executed checks

`modular_rank_compilation.py` is a standalone standard-library checker.
It verifies 945 finite-field matrix factorizations, including rank zero,
rectangular matrices, and characteristic two; both flattenings and the
crossing identity on nine small cases; four rejected invalid modulus or
normalizer inputs; an exceptional-prime rank-drop control; 2,049
nonnegative and 4,097 signed CRT reconstructions; and 50 signed integer
network reconstructions followed by reductions modulo powers of two.
Its output is `modular_rank_checks.json`.

The crossing examples deliberately use matrix-unit pieces

    A_a(x,y,u,v) = [x=a][v=a][y=u].

Each has row and column rank N, so its combined cost is `2 lambda`, but
there are `N = 2^lambda` pieces. Thus this seemingly favorable rank
profile fails the polynomial-piece requirement and does not yield a
new SAT exponent. This negative control tests a material hypothesis,
not only the matrix multiplication implementation.

The exceptional-prime control is `diag(1,3)`: its rank is one modulo
three and two modulo two, five and seven. It demonstrates why a single
favorable characteristic cannot justify the many-prime CRT criterion.
These tests do not compute or prove asymptotic ranks of the Anthropic
pieces; the separately produced Fock-piece probes address small examples
of that different question.

The signed/two-adic negative control uses the one-wire network value
`(-3)*7 + 5*(-2) = -31`. Modulo `5*7*11 = 385`, its least nonnegative
CRT lift is 354. Reducing that lift modulo 32 gives 2, whereas the correct
integer value gives 1. Signed CRT first recovers -31 and therefore the
correct residue. This directly tests the required integer bridge.
