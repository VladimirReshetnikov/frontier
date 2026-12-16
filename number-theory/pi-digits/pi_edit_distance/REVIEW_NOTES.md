# Internal mathematical review notes

These are internal written reviews of the mathematical arguments, not independent expert peer review and not Lean kernel certificates. The source and supplementary-input boundaries in the paper take precedence.


---

# Mathematical review of the central argument

Reviewed the current `output/pi_edit_distance/pi_edit_distance.tex` through its application and switching sections, together with the complete `scope_section.tex`. I also reconsidered the weighted affine fragment previously supplied. This is a written-proof review. It neither verifies the deep imported CPST nor replaces a kernel proof of the new deductions.

## Verdict

**No fatal mathematical gap was identified in the central edit-distance argument or the scope counterexample. No theorem correction is presently required.** The conditional status of the infinite arithmetic results is accurately retained. The finite transport theorem and the normality/barrier results do not require CPST.

## Specific points checked

1. **Disjoint edit charges.** A monotone alignment assigns each deletion/substitution to its source symbol and each insertion to an original-source gap. A source interval is charged only insertions strictly internal to that interval. Thus disjoint intervals have disjoint charges, including adjacent intervals and intervals containing deleted symbols. A deletion/substitution affects at most k starts of contained k-factors; an insertion affects at most k−1. An undamaged factor maps to a contiguous unchanged target factor. Passing from occurrences to distinct words is sound: a word whose every occurrence is damaged can be assigned one damaged occurrence, and distinct words require different starts. This proves V_j≤p_v(k_j)+k_j e_j and the rounded positive-part sum.

2. **Arbitrary target length.** No proof step requires source and target to have equal lengths. Empty targets and targets shorter than the factor length have dictionary size zero and are covered. Targets longer than the source are also covered: internal insertion counts are charged, and the dictionary bound is independent of their length. The full-prefix theorem applies the same source intervals directly, so it avoids unnecessary alignment restriction subtleties.

3. **Dyadic growth and uniformity.** With k_s=max(k0,L(2s)+1), all k_s-factors inside [s,2s) are distinct whenever k_s≤s. L(T)=o(T) implies k_s/s→0, so the exact integer summand tends to infinity. The eligible annuli number ((1−alpha)/log 2) log N+O(1), and their smallest scale tends to infinity. Consequently even the minimum summand on these annuli tends to infinity. The proof does not interchange a target-dependent threshold with an infimum: all certificates depend only on source, C, k0 and N. Uniform L(T)=o(T) gives the family version.

4. **Piecewise switching.** Every cell without a charged edit maps contiguously into the target. If it is forbidden in every model piece, its image crosses a join strictly internally. Disjoint unedited source cells have disjoint target interiors, so their joins are distinct. This establishes ED+J−1≥number of cells even for arbitrarily short, long, or empty model pieces. The stronger vocabulary paragraph correctly charges both each piece's vocabulary and cross-join factors. Its rounded coefficient C+1 is valid because C is an integer. A replacement by real C without rounding C upward would require care; the manuscript already defines integer C and explains ceiling reduction.

5. **Unit induction and mixed schedules.** The representation height is used consistently. Eliminating a coordinate on a fixed rational hyperplane leaves an unbounded projected height comparable to the original; zero transformed coefficients are harmless because zero values are excluded. The nearest-integer proof handles p=0. For labelled radix factors, equal labels give a common digit integer and a common product, so ||(Q_j−Q_i)x||<2^(−k). Q_j>Q_i ensures a nonzero multiplier. The finite small-height exception is uniform over schedules. The labelled qualification is essential and is explicitly retained. No frequency claim for unlabelled arbitrary schedules is made.

6. **Automata, substitutions and rotations.** The q*m^2*k substitution vocabulary bound follows from two adjacent substitution blocks. The padding state gives q*(m+1)^2*k for index automata; the distinction between indexing base and digit base is respected. Rotation coding bounds require the stated consistent half-open convention and are valid under it. These applications share a fixed complexity constant before N tends to infinity.

7. **Normality implies linear separation.** For a fixed k, normality gives uniform occurrence estimates over the finite set of b^k words. Every target dictionary has at most Ck words, so at least (1−Ck/b^k)N−o(N) source starts have absent words. All these starts must be damaged, at cost at most k per edit. This proves the displayed liminf bound uniformly over target dictionaries and target lengths. Removing an arbitrary o(N) prefix changes each fixed-word count by o(N), so the suffix statement is sound.

8. **Biased Bernoulli barrier.** The model counting bound is valid even for targets shorter than k: dictionary enlargement and padding the short suffix only overcount. Its exponential rate is zero, with k fixed first, M tending to infinity second, and k subsequently made arbitrarily large. This also gives the uniform subexponential count over M in [N−delta*N,N+delta*N]. The edit-ball count chooses deletions, binary flips among retained symbols, insertion positions in the final word, and inserted bits; every monotone alignment is represented, with overcount harmless. The entropy upper bound applies uniformly to all valid triples. Its stated rational margin A(0.01)<0.19<0.25<log(4/3) is correct. Every binary output word has probability at most (3/4)^N, so the union bound is exponentially summable. Borel–Cantelli and a countable intersection over integer C,k0 give the claimed uniform 1/100 coefficient. The suffix lower bound follows from ED(prefix,v)≤m_N+ED(suffix,v). This is an unconditional logical barrier, with no assertion that the random seed belongs to the period field.

9. **Growing affine families.** The weighted coefficient estimate is used on the fixed form pi*X−pi*Y−Z, with coordinates A*Q_j,A*Q_i and nearest integer Z. Its prime-to-S cost is fr_S(A)^2 and height O(|A| B0^T). Equal labelled blocks for (A*pi+B)/D yield ||A(Q_j−Q_i)pi||<D*2^(−k), regardless of how large D*2^(−k) is. Therefore k log2≤eps*T log B0+(2+eps)log|A|+log D+K_eps. The condition log(|A|D)≤f(N)=o(N^alpha) makes the repetition ratio uniformly small on every T in [N^alpha,N]. The fragment correctly reproves this triangular-family estimate instead of applying fixed-number uniformity without justification. The dyadic transport and switching proofs then apply unchanged.

## Optional clarity edits, not mathematical repairs

- In the entropy estimate, one could clarify “monotonicity” by saying: for fixed r, first increase the binomial upper index to (1+delta)N; then increase r to delta*N, which remains below half of that upper index. The current assertion is nevertheless correct.
- The strictness counterexample is a binary, fixed-base statement. To prevent a reader from interpreting it as a simultaneous all-radix probabilistic construction, an optional closing sentence is: “This counterexample concerns the fixed-base edit conclusion; no simultaneous claim for all numeral bases is needed for that logical separation.” The current text does not explicitly assert such a simultaneous construction.

No main-source edits were made. The finite test results supplement the proofs but were not used as a substitute for any asymptotic step.


---

# Independent review of the arithmetic and BBP sections

Reviewed files:

- `weighted_section.tex`.
- `bbp_sections.tex`.
- The imported-input, S-unit, and mixed-radix sections in `output/pi_edit_distance/pi_edit_distance.tex`.
- The corresponding weighted-elimination statement and proof in the newly supplied `sources/pi_weighted_blocks/pi_weighted_blocks/pi_weighted_blocks.tex`, to check the attribution.

## Conclusion

I found **no mathematical error requiring correction** in the reviewed arguments. The source attribution to the seventh attachment is appropriate: its weighted coordinate-elimination theorem already contains arbitrary smooth multipliers and the fixed-coefficient S-unit bounds. The new affine-family application correctly obtains the uniformity needed when the affine map changes with N. All uses of the imported Subspace Theorem keep the dimension, the coefficient forms, and the finite prime set fixed before application.

This is an independent manuscript-level proof review, not a rebuild or transitive axiom audit of the upstream Lean development.

## 1. Imported input, field membership, and the S-unit induction

The stated coordinate-finite-place specialization agrees with the upstream `integer_subspace` interface previously inspected. Its essential features are retained: integer vectors need not be primitive; exceptional subspaces are rational; the archimedean forms may have coefficients in the specified curve-period field; coordinate forms at finite primes are algebraic.

The integral admitting pi is legitimate for the stated field. On the localization of the affine line away from the poles i and -i, dt/(1+t^2) is a regular algebraic differential, and the path from 0 to 1 has algebraic endpoints. Field closure then admits rational affine images; a nonzero rational multiple of an irrational number plus a rational number is irrational.

For Lemma `lem:linear`, the product of the chosen local forms is exactly |L(u)|/u_j. The selected coefficient beta_j is nonzero, so the forms are independent. The rational exceptional hyperplane expresses an eliminated integer S-unit coordinate as a fixed rational combination of the retained coordinates, giving H'<=H<=K_a H'. This comparison prevents unbounded original height from being carried by a discarded zero-coefficient coordinate. The proof correctly retains zero coefficients during induction. The substituted form cannot be identically zero on the relevant sequence because the original values are nonzero.

For Lemma `lem:nearest`, the nearest integer p has |p|<=sum_i|beta_i|H+1/2, so the displayed bound ||z||<=K_beta H with K_beta=1+sum_i|beta_i| is safe. The finite-place product contributes product_{p' in S}|p|_{p'}<=1. If p=0 and S is nonempty, this product vanishes; the Subspace Theorem still applies and the exceptional-hyperplane argument handles that case. The comparison H^{-eta}<=||z||^{-eta/2} holds for all sufficiently large H. Both branches of the rational relation are valid: eliminate a unit if a_0=0; otherwise replace p by a fixed rational combination and invoke `lem:linear`.

The signed multiplier corollary has only finitely many coefficient patterns. Its threshold can therefore be chosen uniformly over them, while the representation height is allowed to exceed the actual multiplier. The text explicitly preserves this distinction and does not let sparsity or coefficient bounds grow with the height.

## 2. Uniform mixed-radix nonrepetition

The labelled factor identity is exact. Equal radices and digits over a block give the same product P and digit integer A; the two terminal fractional tails lie in (0,1), so |x_i-x_j|<1/P<=2^{-k}. The strict inequality is justified, including blocks abutting endpoints of the inspected prefix.

For starts i<j<=Ak, Q_j<=B^{Ak}, while Q_i and Q_j are distinct positive S-units. Choosing eta A log B<log 2 makes the lower bound exceed 2^{-k}. For heights below the arithmetic threshold, the possible pairs (Q_i,Q_j) form a finite set and irrationality supplies the required positive minimum distance. This closes the uniform small-height loophole, independently of the radix schedule.

The consequences R(k)<=p(k) and L(T)=o(T) are correct. In the latter argument, a repeated length ell>=delta T block wholly inside the prefix has later start at most T<=ell/delta, contradicting the uniform first-repeat result. All lower thresholds depend only on the fixed number, radix set, and comparison constant, not on the schedule.

The radix label restriction is explicit and necessary. The statement does not incorrectly transfer the labelled-word complexity bound to the unlabelled digit sequence under arbitrary schedules.

## 3. Weighted coordinate elimination

The convention fr_S(0)=1 makes zero-coordinate deletion preserve the weight exactly. If the free coordinate is deleted, the remaining marking is all-constrained. Otherwise its nonzero coefficient survives. Induction at exponent epsilon/2, rather than epsilon, correctly deals with arbitrary induction constants.

When all coordinates are nonzero, the local products are:

- One free coordinate y: |L(z)|P_S(z) product_{p in S}|y|_p.
- All coordinates constrained, projection X_j replaced by L: |L(z)|P_S(z)/|z_j|.

Both are at most |L(z)|P_S(z). The forms are independent by the designated nonzero coefficient. The proof eliminates the free coordinate whenever its hyperplane coefficient is nonzero. If that coefficient is zero and a constrained coordinate is eliminated, the free coefficient of L is unchanged, exactly as required. Retained prime-to-S factors give P_S(z')<=P_S(z), and rational elimination gives comparable heights. The proof therefore closes in all marking cases.

The reduction from failure of a global positive constant to an unbounded sequence with |L(z)|P_S(z)<=H(z)^{-epsilon} is valid: finitely many nonzero values at bounded height have positive scaled minimum. The subsequent argument actually excludes every unbounded sequence satisfying this displayed inequality. Taking a minimum over the finite remaining vectors yields the stated global constant.

The seventh attachment contains precisely this weighted theorem and the same coordinate-descending proof structure. The manuscript appropriately attributes it and does not claim arbitrary smooth multipliers or the absence of exponent clustering as new relative to that attachment.

## 4. Varying affine families

For L(X,Y,Z)=pi X-pi Y-Z, constrained X=AU and Y=AV, and free nearest integer Z=p, both constrained prime-to-S parts are fr_S(A), including negative A. The value is nonzero because A(U-V) is a nonzero integer. The height bound (2+2pi)|A|max(U,V) is generous but valid. Thus the constant is uniform in A,U,V; the coefficients of L have not changed.

For x=(A pi+B)/D, multiplication of the matching-tail estimate by D uses the valid circle inequality ||Dy||<=D||y||. The term B(Q_j-Q_i) is integral and disappears. This works even if D2^{-k}>1. Combining with the weighted lower bound gives

    k log 2 <= epsilon T log B0 +(2+epsilon)log|A|+log D+K_epsilon,

with K_epsilon made nonnegative if necessary. Replacing the coefficient terms by (2+epsilon)f(N) is valid because both log|A| and log D are nonnegative.

For all T in [N^alpha,N], division by T yields a bound whose error term tends to zero uniformly over allowed A,B,D and schedules, because f(N)=o(N^alpha). Only after N tends to infinity is epsilon sent to zero. This quantifier order is correct. It supplies uniform sublinear repeated-factor length for a family that itself changes with N, rather than incorrectly appealing to a fixed-number threshold.

The dyadic annuli used later satisfy T=2s in the required interval, and k_s/s<=2eta_N+(k0+1)/N^alpha uniformly. Hence every finite edit-certificate summand diverges uniformly while the number of annuli is asymptotic to ((1-alpha)/log 2)log N. The full-prefix and piecewise-model extensions use the same disjoint intervals and forbidden-cell lemma, respectively. The unbounded integer B needs no height condition: the proof eliminates it exactly, and only B modulo D affects the fractional part.

## 5. BBP positivity, truncation, and discrepancy

The positive decomposition of R is an exact algebraic identity. The three terms arise from two copies of 1/(8t+1)-1/(8t+4), and one copy each of its differences with 1/(8t+5) and 1/(8t+6). Their numerators sum to 15. For t>0 their denominators strictly exceed 64t^2, giving R(t)<15/(64t^2). Thus T_n<1/[64(n+1)^2], including n=0.

The lookahead remainder is exactly 16^{-ell_n}T_{n+ell_n}. It is positive and its displayed upper bound is valid. For ell_n=n the manuscript deliberately relaxes the denominator (2n+1)^2 to (n+1)^2 in some estimates; this only weakens the bound.

For discrepancy, discarding M indices costs at most M/N in each comparison, not twice that. For the remaining indices the circular displacement is at most delta. Expanding or shrinking a test arc changes its length by at most 2delta; the full and empty cases satisfy the same estimate. This proves |D_N(y)-D_N(z)|<=M/N+2delta. The choice M=ceil(log_16 N) is between 0 and N-1 for every N>=2 and gives the stated (ceil(log_16 N)+1/32)/N bound. The half-open arc convention introduces no extra point count because the actual remainder bound is strict.

The Fourier calculation uses the valid circle Lipschitz constant 2pi|h| and the pointwise upper bound min(2,pi|h|16^{-n}/32). Splitting the infinite majorant at m=ceil(log_16(1+|h|)) gives a geometric tail at most pi/30. The estimate is valid even when m>N, since the infinite majorant merely overcounts. The resulting bound is independent of N and depends logarithmically on |h|.

The normality equivalence transfers cancellation for each fixed nonzero h but does not prove any such cancellation. The manuscript correctly states this limit and does not infer distribution from closeness alone.

## 6. Cylinder boundaries and the unconditional pi specialization

The distance from {16^n x} to the grid of endpoints of length-r hexadecimal cylinders is exactly

    16^{-r} ||16^{n+r}x||.

The assumed irrationality bound therefore makes it greater than 16^{-(nu-1)n-nu r}. Under the stated lookahead condition, the perturbation cannot cross any endpoint, including zero. The r_n=0 case is vacuous. The denominator 16^{n+r_n} tends to infinity uniformly with n because r_n>=0.

The published upper bound mu(pi)<8 implies ||q pi||>q^{-7} for all sufficiently large q. To obtain the strict inequality, one may choose an intermediate exponent strictly between mu(pi) and 8; this standard implication is legitimate. With nu=8, r_n=floor(n/8), and ell_n=8n, the condition 7n+8r_n<=8n holds. The BBP remainder is strictly below 16^{-ell_n}, so the application is sound. The source does not claim a computable numerical threshold, and the finite checks are properly separated from the eventual proof.

## 7. The square-position counterexample

For xi=sum_{j>=1}16^{-j^2}, the hexadecimal digits are exactly the stated zero-one sequence, without carries. Infinitely many ones with unbounded gaps exclude eventual periodicity, so xi is irrational; their density is zero.

A factor containing at least two ones contains a consecutive pair, whose gap 2j+1 determines its absolute pair of square positions uniquely. Equality of factors forces equality of starts. Thus repeated factors contain at most one one. The upper bound L(N)<=4sqrt(N)+4 is safe; the exact longest one-containing zero gap can in fact be bounded slightly more sharply, but that is unnecessary.

With k=max(k0,L(N)+1), all length-k source factors are distinct. The transport bound gives ED>=N/k-C-1. Under N>=max(25,k0^2,100(C+1)^2), the manuscript correctly has k<=5sqrt(N) and ED>=sqrt(N)/10. Flipping all floor(sqrt(N)) ones to zero gives the matching O(sqrt(N)) upper bound. The constants are absolute, with only the threshold depending on C,k0.

For u_n={16^n xi}, m=floor(sqrt(n))+1 and d=m^2-n, the bounds 16^{-d}<=u_n<=16^{1-d}/15 are valid. They imply u_n<=1/15, so its circle norm equals u_n. Since d<=2sqrt(n)+1, the displayed subexponential power separation follows, including n=0.

When d>3log_16(n+1)+2, one obtains u_n<1/[240(n+1)^3]<t_n=1/[64(n+1)^2]. Thus u_n has first digit 0 and {u_n-t_n}>15/16 has first digit 15. The exceptional n lie in O(log N)-length intervals before O(sqrt(N)) squares, including the next square just past N, so their count is O(sqrt(N)log N)=o(N). The displacement is exactly t_n on the circle and certainly at most t_n.

The exact sufficient test 15*16^d>1024(n+1)^2 follows by comparing the tail upper bound with t_n. I independently recomputed the four claimed counts with integer arithmetic:

| N | Certified mismatches |
|---:|---:|
| 1024 | 874 |
| 4096 | 3734 |
| 16384 | 15535 |
| 65536 | 63585 |

All match the manuscript. Its disclaimers are correctly scoped: this example does not claim the full sparse S-unit inequalities, field membership, or the Bailey–Crandall rational-forcing hypothesis. It refutes only the stated inference from sublinear repetitions, power-denominator separation, and polynomial circle proximity to agreement of digit labels.

## Final assessment

The reviewed statements have the needed quantifier control, and their constants are valid. No edits are required on mathematical grounds. The only background assumptions are those explicitly identified: the imported curve-period Subspace Theorem for the infinite arithmetic results, classical BBP and normality equivalences for the transfer section, and the published irrationality-measure bound for the unconditional growing-label corollary. The deterministic boundary example and finite computations are independent of the imported theorem.


---

# Audit of the eighth attachment and the classical edit section

Reviewed `sources/pi_common_denominators/pi_common_denominators/pi_common_denominators.tex` and its README, including the product estimate, common-denominator law, multiplier counts, tree-lattice field construction, slow-rate refinement, and BBP criterion. Also checked `classical_section.tex`. No main manuscript edits were made. This is a mathematical proof review, not formal verification or a replay of all finite checks.

## 1. Main results of the eighth paper

The main digit statistic is the least common denominator D_x(W) of separate rational numbers whose initial digit blocks match a fixed list of displayed windows. Under ST(E), for an irrational x in E, its logarithm is lambda_W+o(N), uniformly for a fixed number of windows inside [0,N). The value lambda_W is the fixed point of the union length after shortening every window from the right by lambda_W. For k disjoint n-blocks at O(n) offsets this becomes log_b D=kn/(k+1)+o(n); for two equal-length blocks separated by g it is min((n+g)/2,2n/3)+o(n).

Its arithmetic antecedent permits a fixed number of arbitrary positive integer S-units and moving coefficients of exponential height, with the product of coefficient sizes retained in the lower bound. It does not need exponent clustering. The paper also proves nearly optimal joint multiplier box counts, common rational grid counts with primitive-point constants, and multiplier-averaged Gaussian/Poisson limits.

The strongest limitation result is independent of the new curve-period claim. It constructs transcendental x with the entire integer ST(Qbar(x)), zero binary density of ones, no adjacent ones, and p_x(n)=O(n(log log n)^2). The refinement gives, for every prescribed divergent f,

    p_x(n)/n→infinity,
    p_x(n)=o(n f(n)),
    number_of_ones_x(N)=o(f(N) log N).

It uses the classical algebraic Subspace Theorem plus a separately proved tree-lattice argument. No statement identifies these sparse x as curve periods.

The final BBP result gives an equivalence to normality using the mean logarithm of local close-point counts, tolerating o(N) crowded centers. The required asymptotic local-count estimate is not proved.

## 2. Overlap and attribution for the current manuscript

The eighth paper is another antecedent for arbitrary S-unit/moving-coefficient separation. Together with the seventh weighted-elimination manuscript, it should be credited before presenting the current S-unit specialization or weighted affine application. The eighth product inequality uses the ordinary coefficient product; the seventh keeps the sharper prime-to-S product, so the seventh remains the most direct source for the current exact weighted statement.

No theorem about edit distance, uniform comparison against every linear-complexity vocabulary class, piecewise model switches, or a per-position radix-labelled expansion appears in the eighth paper. The current all-C superlogarithmic edit theorem, finite transport certificate, labelled varying-radix conclusion, and simultaneous affine-family application remain distinct deductions.

The common-denominator uniform law is separate from normality; the paper explicitly distinguishes it from the abundance consequence that normality does imply. The same distinction is respected in the current draft's use of early nonrepetition versus edit resistance.

## 3. Mathematical checks and outcome

**No definite fatal flaw was identified in the inspected eighth-paper arguments.** The field barrier is substantial, so any use should cite it as an explicit supplementary theorem rather than implying the current elementary Bernoulli construction establishes the same arithmetic hypotheses.

### Moving product and common denominators

- The minimal rational subspace proof correctly selects coordinates so that every unreplaced coordinate is a y_i=c_i u_i. If y_i alone have full rank, one of them can be replaced by the nonzero form. Otherwise p is appended and has coefficient −1. Finite-place smooth factors cancel and omitted coefficient factors are at least one. Dimension one gives a fixed positive product lower bound.
- The simultaneous-return congruence uses more than q vectors in disjoint radix position boxes. Their differences have product cost at most bq, are nonzero by disjoint-digit uniqueness, and yield the contradiction k*b^(−h)/q. Terms with zero allotted length are zero and cause no difficulty.
- Overlapping windows can be cut at their endpoints, since every subinterval inherits the zero-distance estimate. Conversely a return for each connected union component supplies every original test.
- The upper common-denominator bound uses a small enlargement of the windows, a simultaneous return, a matching lower bound on the chosen return denominator, and the subexponential distance to cylinder endpoints. This avoids the usual incorrect inference that closeness alone gives the same finite digit word. The uniform O(N)-range is retained after enlargement.

### Joint counts and rational grids

- The frequency multiplicity bound is justified by disjoint translates of a fiber using b^S independent digit assignments. Its box cardinality and the spacing bound match, so multiplicity cancels in the inverse-distance sum.
- Grouping by connected digit-position components bounds the product of new coefficient sizes by a constant times b^S; zero-length components are explicitly treated. Exact resonances cancel against the singular reference law.
- Fourier smoothing controls the boundary via uniform marginals without assuming joint independence of off-grid arcs. The cutoff tail is negligible with the displayed exponential cutoff.
- Primitive common-denominator counting uses exact Mobius inversion. The zero-count threshold limits the tail range, and the displayed tail exponent relative to the main term is negative above the stated threshold.

### Field construction and slow-rate refinement

I checked the following delicate steps rather than treating the named nondivergence sources as black boxes:

- Polynomial coordinates of lattice wedges have uniformly bounded degree. A fixed algebraic specialization with subexponentially short-vector control supplies uniform lower bounds on all sublattice covolumes. Interpolation transfers their suprema to a fixed free-bit cylinder.
- The single-drop estimate uses the parent cylinder's diameter and a Lipschitz bound to keep its next free bit at position O(t). A maximal separated subset and Lagrange interpolation cover the small-value set by boundedly many exponentially short intervals. Conditional free-bit mass tends to zero at the required rate.
- Flag selection admits at most m insertions on each branch. At a good point, a short vector enlarges the largest flag member not containing it, producing either a selected or insertable subspace of too-small covolume. The enlarged space is comparable with the full flag.
- The minimizing rational subspace has proper dimension because its weight is at most w(0)=0 while the whole-space weight is positive. Greedy row elimination preserves prefix ranks, including negative weights and ties, and gives the required nonnegative quotient weights on every rational subspace.
- One real algebraic specialization preserving all generic restricted ranks exists: all relevant minors have bounded degree over one finitely generated coefficient field, and an algebraic element of sufficiently large relative degree avoids every nonzero such minor at once. The subsequent ST(E) argument supplies the reference shortest-vector bound.
- The slow-rate refinement obtains conditional small probabilities after fixing a short prefix, thickens the events into finite-prefix events, and avoids all late tests by a finite-delay induction. The compact intersection is nonempty; no false claim of positive limiting measure is used. Uncountably many disjoint prescribed supports, followed by deletion of the countably many elements algebraic over E, give the asserted transcendental family.

These checks support treating the field result as a written theorem from the attachment. They do not amount to an independently formalized proof.

## 4. Direct no-universal-rate consequence for our edit statistic

This inference is valid and useful. It uses the **ones-count clause**, not factor complexity alone.

Fix any function f(N)→infinity. The eighth paper's slow-rate theorem supplies an irrational transcendental x with ST(Qbar(x)) and

    S_x(N)=number_of_ones_in_its_first_N_binary_digits
           =o(f(N) log N).

For every fixed integer C,k0≥1, the all-zero word 0^N belongs to Models(C,k0). Replacing its ones by zeros gives

    E_x(N):=inf_{v in Models(C,k0)} ED(w_x[0,N),v)
              ≤ ED(w_x[0,N),0^N) ≤ S_x(N).

The current proof of the main edit theorem only uses ST(E), field closure, and irrationality of the chosen coefficient. It therefore applies with E=Qbar(x), even though x is not asserted to be a curve period, and gives

    E_x(N)/log N→infinity,
    E_x(N)/(f(N) log N)→0.

For each fixed 0<alpha<1 the same statements hold for the suffix [ceil(N^alpha),N): its all-zero target belongs to the class, and its ones count is at most S_x(N). The lower bound follows from the same dyadic theorem.

Thus **there is no prescribed divergent multiplicative rate f(N) beyond log N valid for every irrational generator in a field satisfying the abstract integer Subspace Theorem**. A different x is chosen for each prescribed f. This is sharpness of the general qualitative theorem, using the eighth field construction as an additional explicit input. It is not a theorem that pi lacks an effective or stronger rate; pi has extra structure, and the earlier explicit quantitative papers already exploit some of it. It also does not turn the elementary biased example in the current scope section into a full-ST example.

Suggested short corollary wording:

> Assuming the sparse-field construction in the supplied common-denominator manuscript, for every f(N)→infinity there is a real transcendental x with ST(Qbar(x)) such that, for every fixed C,k0 and alpha, its corresponding minimum edit distance grows faster than log N but is o(f(N) log N). Consequently the abstract ST hypotheses alone provide no universal divergent multiplicative rate for the edit theorem.

## 5. Classical unconditional section

The argument in `classical_section.tex` is mathematically correct assuming the quoted classical irrationality bound mu(pi)<8 (and the sharper source for its optional decimal).

- mu(pi)<8 implies ||q*pi||>q^(−7) for all sufficiently large integers q. The formulation extends to unreduced fractions: reduced denominators growing are covered, and finitely many smaller reduced fractions have a positive distance from pi.
- A finite period-p block at offset s agrees with a repeating rational a/(b^p−1) to error strictly less than b^(−k). The endpoint cases a=0 and a=b^p−1 are legitimate, including the repeating value 1 for a block of digits b−1.
- Hence q=b^s(b^p−1) gives ||q*pi||<b^(p−k), while the lower bound is greater than b^(−7(s+p)). The resulting k<7s+8p is correct and uniform for fixed p≤P.
- For lambda>8, the length ceil(lambda^(j+1))−ceil(lambda^j) exceeds 7*ceil(lambda^j)+8P eventually. These disjoint cells are forbidden in every bounded-period model. Counting cells in [N^alpha,N) gives ((1−alpha)/log lambda)log N+O(1). The switching lemma yields the bound for ED+J, and lambda decreasing to 8 gives the stated liminf constant.
- Starting at a fixed sufficiently large cell gives 1/log 8 for full prefixes. For J=1 the additive one disappears after normalization.
- With any nu>mu(pi), the same algebra gives k<(nu−1)s+nu p and cells with lambda>nu, so replacement of log 8 by log nu is valid. The numerical choice 7.104 still requires its cited classical source to support nu>mu(pi); that is a provenance check rather than an issue in the proof.

No mathematical correction to this section is required. It accurately distinguishes an unconditional logarithmic result for bounded periods from the imported-input superlogarithmic result for arbitrary fixed linear complexity.
