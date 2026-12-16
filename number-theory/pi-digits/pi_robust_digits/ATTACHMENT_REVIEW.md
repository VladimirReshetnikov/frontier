# Review of the eight supplied manuscripts

The paper's comparison table records all eight attachments. The principal
arithmetic input is shared: the specified integer-vector curve-period
Subspace Theorem. The weighted-block attachment already establishes the
weighted prime-to-S inequality; this archive credits it and supplies an
alternative coordinate-descent proof. No fresh upstream Lean build was
performed. The mathematical reviews below are distinct from the exact
finite certificate checks.

The earlier digit-change, local-block, sparse-block, sparse-complexity,
block-complexity, and hierarchical-digit papers were compared at the
level of their definitions, main theorem statements, arithmetic
reductions, and relevant BBP/complexity arguments. Their longer
quantitative interpolation appendices are not dependencies of the new
proofs and were not independently rebuilt. The prior quantitative
G(N)=(log N)^(3/2)/log log N bound for two-template Hamming comparisons
is not improved as a rate by our qualitative result.

Our main addition allows every fixed linear vocabulary coefficient,
insertions and deletions, arbitrary comparison lengths, adaptive choice
of models, and growing rational affine transforms. Its prefix and
block-order deductions are proved in full. The following detailed review
explains how the latest attachment changes the attribution and the
limitation statements.

# Narrow audit of the eighth attachment

Audited source:

`sources/pi_common_denominators_1/pi_common_denominators/pi_common_denominators.tex`

Scope: the moving-coefficient input, simultaneous-return lemmas, common-denominator law, multiplier box discrepancy, and rational-point counting argument. The sparse-field/barrier construction is reviewed separately below. These are mathematical proof checks; no Lean build or formal verification is claimed.

## Conclusion

No mathematical defect was found in the main common-denominator or discrepancy proof. The displayed exponent `k*n/(k+1)` and the overlap fixed-point law follow from the stated input, with the claimed uniformity. The proof is substantially stronger than a generic Dirichlet upper bound because it uses the arithmetic input both to exclude early simultaneous returns and to supply an endpoint buffer for one-sided radix cylinders.

The input is the same integer-vector curve-period Subspace Theorem used in the present paper. The eighth attachment's product bound with ordinary factors `max(1,abs(c_i))` is already a consequence of the stronger prime-to-S weighted inequality in attachment 7. Its common-denominator, sharp count-error, and primitive-point conclusions are new applications relative to attachment 7 and should be credited to attachment 8.

## Main denominator law

For windows `(a_i,ell_i)`, define

`U(t) = length(union_i [a_i, a_i + max(ell_i-t,0)))`

and let `lambda` be its unique fixed point. For an irrational real curve period, the supplied proof establishes

`log_b D(W) = lambda + o(N)`

uniformly for a fixed maximum number of windows contained in `[0,N)`.

Important checks:

1. In the disjoint-return lemma, the supposed violation makes `log_b q = O(N)`, so the unrestricted-looking denominator still falls within the allowed exponential height range. Trimming by `h=floor(delta*N/(2*k))` leaves enough capacity to choose integer digit capacities whose sum is `floor(log_b q)+1`.
2. Pigeonholing the numerator sums modulo `q` produces a nonzero coefficient vector with product at most `b*q`. Its frequency sum is nonzero because the auxiliary radix digits occupy disjoint integer places. This is stronger than an unsupported assertion that signed powers cannot cancel.
3. The approximation error multiplied by the coefficient product is at most `b*k*b^(-h)`, contradicting the moving-coefficient estimate uniformly.
4. Overlap is handled correctly: subdividing at endpoints gives at most `2*k` disjoint pieces, each inheriting a return test. Conversely, component-wise simultaneous approximation yields `q <= b^S` for union length `S`, and every original subwindow inherits the component test.
5. For the lower bound on the least denominator, rounding `t=log_b q` upward alters the union length by at most `k`. Monotonicity then gives `t >= lambda-o(N)`.
6. For the upper bound, the deliberately enlarged tests have union length between `lambda` and `lambda+k*(delta*N+1)`. Pigeonholing gives a return and the lower-return lemma forces its denominator to be at least `b^(S-o(N))`. This supplies the extra denominator factor that makes the rational error `b^(-ell_i-delta*N+o(N))`.
7. The distance to the nearer endpoint of the actual cylinder is exactly `b^(-ell_i)*||b^(a_i+ell_i)*x||`, bounded below by `b^(-ell_i-o(N))`. Thus the two-sided approximant really lies in the required half-open cylinder. This resolves the principal sign/boundary issue in the argument.

For disjoint equal lengths, `U(t)=k*(n-t)` at the fixed point, giving `lambda=k*n/(k+1)`. For two equal windows separated by `g`, `U(t)=(n-t)+min(g,n-t)` at the fixed point, giving `min((n+g)/2,2*n/3)`. Both displayed corollaries are correct.

## Joint discrepancy with arbitrary overlaps

The count estimate

`| count_J(F_a(h*x) in B) - H*mu_a(B) | <= b^(o(N))`

is credible and proved with the needed uniformity, for fixed dimension, offsets `O(N)`, `H <= b^(C*N)`, arbitrary translated multiplier intervals, and arbitrary axis boxes. The comparison measure is correctly the pushforward of one uniform seed; it is not falsely replaced by product Haar measure when windows overlap.

Key proof checks:

* The frequency-fiber bound is valid. Assigning each occupied radix place to one interval constructs `b^S` distinct-frequency translation vectors. Translates of a single fiber are disjoint and lie in an integer box of cardinality `3^k*V`, giving multiplicity at most `3^k*V*b^(-S)`.
* Grouping overlapping frequency intervals by connected component reduces the coefficient product for a nonzero frequency difference to a fixed constant times `b^S`. The zero-length components are retained separately. The moving-coefficient estimate therefore gives spacing `b^(-S-o(N))`, including separation from zero.
* The reciprocal-distance sum is bounded by spacing inverse times a logarithm. Multiplicity `V*b^(-S)` and Fourier weight `1/V` cancel the factor `b^S`; the remaining loss is subexponential.
* Exact resonances cancel between the empirical and reference laws. Equal nonzero frequencies are counted with multiplicity, rather than assumed distinct.
* The triangular-kernel smoothing has valid upper and lower bounds at half-open endpoints. Uniform one-coordinate marginals bound the reference boundary strips by `O(rho)`, even though the joint measure is singular.
* The chosen Fourier cutoff makes the tail and `H*rho` negligible. There are only polynomially many coefficient groups, which preserves a uniform `b^(o(N))` error. A translated multiplier interval changes only a phase in its geometric sum, so no bound on the first multiplier is needed.

The relative discrepancy `H^(-1+o(1))` follows when `H=b^(theta*N+o(N))` with fixed positive `theta`. The estimate can be vacuous for very small `H`; the attachment states this limitation correctly. It gives no control of the individual multiplier `h=1`.

## Rational-point count above the threshold

The subsequent asymptotics

`M(Q) ~ Q^(k+1)/((k+1)*B^k)`

and

`M_primitive(Q) ~ Q^(k+1)/((k+1)*zeta(k+1)*B^k)`

also pass this narrow read. For `q<=B`, the half-open cylinder contains at most one fraction with that denominator. The moving arcs have the stated sign conventions; rounding each arc to radix cells makes the disjoint-window independence argument exact. Freezing the arcs on finitely many denominator intervals and then taking a Riemann-sum limit gives the first constant. Möbius inversion gives the primitive factor. The tail error, after division by the main term, is `B^(-k*delta+o(1))`, as claimed.

## Relation to the present block-order result

The statistics differ:

* Attachment 8 minimizes a common denominator for **separate fractions anywhere inside the displayed cylinders**. Even overlapping windows need not arise by shifting one common fraction.
* Our block-order theorem concerns the **exact block integer** `V=floor(b^m*{b^n*pi})`, its gcd with `b^m`, and the additive order of that specific residue.

For one macroscopic block, attachment 8 gives a smallest matching denominator `b^(m/2+o(m))`. Our theorem gives the reduced denominator of the exact cylinder's left endpoint `V/b^m` as `b^(m-o(m))`. These are compatible: a different rational inside the cylinder can have a much smaller denominator than its left endpoint.

Indeed the common-denominator law alone would give only `gcd(V,b^m) <= b^(m/2+o(m))` by using the left endpoint as one candidate. It does not replace our stronger `gcd(V,b^m)=b^(o(m))` conclusion. The one-coordinate arithmetic input of attachment 8 does imply that stronger conclusion by our existing short proof, but the attachment does not state it.

The exact full-cycle prefix law remains a separate finite-group consequence of the small gcd. It does not follow by silently identifying a multiplier of `V/b^m` with the corresponding multiplier of the original irrational tail; the accumulated truncation error can be large over a full cycle.


## Separate review of the sparse-field construction

The supplied `thm:barrier` and `cor:norate` were reviewed at their principal
proof steps. No substantive gap was found in those inspected steps:

- The polynomial small-set bound is applied on sparse digit cylinders
  with a uniform upper bound on the next free-bit position.
- The flag construction selects at most the ambient dimension many
  rational subspaces on each branch. Its drop estimate controls every
  selected member without summing over all rational subspaces.
- Weighted elimination on a rational subspace of minimum total weight
  preserves prefix ranks; this handles ties and negative weights.
- A real algebraic specialization of sufficiently high degree preserves
  all restricted minors simultaneously, since their degrees are bounded
  and all coefficients belong to one finitely generated field.
- The bad events can be enlarged to finite-prefix events with small
  conditional probability after a fixed earlier prefix.
- The avoidance induction uses
  2^(-i-L_i-1)*2^(L_i-1)=2^(-i-2), whose sum over i>=1 is 1/4.
  It produces nonempty nested compact sets. Positive probability of the
  infinite intersection is neither proved nor needed.

The final paper therefore imports the sparse-field theorem with explicit
attribution. It does not reproduce or claim that construction as new.
Its edit-rate corollary follows immediately: replacing every binary one
by zero gives an edit upper bound o(f(N) log N), while early distinctness
gives the new lower bound omega(log N). This proves the absence of a
universal prescribed divergent factor from the generic field hypothesis
alone. The sparse generator is not identified as a curve period.

## Checks on the new arguments

The uniform affine estimates, common-prefix inequality, and edit charging
argument were reviewed independently. The edit alignment treats an
insertion at a piece boundary separately from an insertion in its
interior. Thresholds may depend on each fixed partition parameter but
are uniform over all permitted affine maps and comparison words.

The normality implication is limited to the untransformed comparison
class: E edits spoil at most rE occurrences of length-r source factors.
Normality controls their adaptive comparison vocabulary because there
are only finitely many length-r words. The growing-affine statement is
not claimed to follow from normality alone.

A digit-index convention error in the square construction was corrected
during review: a term a^(-j^2) occupies zero-based digit index j^2-1.
The automaton statement explicitly fixes the index base and specifies
most-significant-digit-first input. The final packaged exact polynomial
certificate was recomputed and agrees with its rational receipt.
