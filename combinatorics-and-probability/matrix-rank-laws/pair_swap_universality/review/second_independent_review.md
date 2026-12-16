# Independent mathematical review: pair-swap universality

This is an independent mathematical review performed during the research session. The substantive counting steps and constants checked below are consistent.

## 1. Regular-frame orbit statement in characteristic two

Let e be the all-ones vector of F_2^m. An ordered independent j-frame is regular if e is not in its span. Two regular frames with the same Gram matrix lie in one orbit of O(m,2).

For odd m, split V=<e> orthogonally plus E=e-perp. Since e.e=1, E is symplectic. Write v_i=a_i e+u_i, with a_i=v_i.v_i prescribed by the Gram diagonal. The u_i are independent: a dependence among them would give either a dependence of the v_i or e in their span. Their alternating Gram matrix is H+(a_i a_j). Symplectic Witt extension maps one projected frame to the other and extends by fixing e.

For even m, choose f with e.f=1 and f.f=1 and split V=<e,f> orthogonally plus a symplectic E. Write v_i=a_i f+b_i e+u_i, where a_i=H_ii. The following isometries fix e:

g_v,alpha(f)=f+v+alpha e; g_v,alpha(u)=u+(v.u)e for u in E; g_v,alpha(e)=e.

Here v is arbitrary in E and alpha is arbitrary in F_2. Direct expansion checks preservation of the bilinear form. If all a_i=0, the u_i are independent, so symplectic Witt maps them and a choice of v adjusts all b_i. If some a_i=1, apply the same invertible change of frame coordinates to both frames to make a_1=1 and a_i=0 for i>1. An isometry of the displayed form sends v_1 to f. Then the e-coefficient of each remaining v_i is H_1i, and their E-components are independent with Gram H_ij for i,j>1. Symplectic Witt extends their matching and fixes e,f. This proves the claim without applying the false unrestricted Witt theorem for symmetric forms in characteristic two.

## 2. Frame counts

For prescribed symmetric j-by-j H, let R_m(H) count regular frames and F_m(H) count all independent frames. Put B_m=2^(mj-j(j+1)/2).

Sequential construction of a regular frame has at step k, 0<=k<j, exactly 2^(m-k-1) solutions to the k off-diagonal inner-product constraints and the norm constraint. These linear constraints are independent because e is outside the existing span. At most 2^(k+1) candidates lie in span(e,v_1,...,v_k), so

1-delta_m <= R_m(H)/B_m <= 1,
delta_m=(4/3)(4^j-1)2^(-m).

The bound remains valid when its lower bound is negative. Frames containing e have a unique nonzero coefficient vector a with Ya=e. After a fixed basis change sending a to the last standard basis vector, the other j-1 columns form a regular frame. Hence

0 <= (F_m(H)-R_m(H))/B_m <= 2^(2j-m).

## 3. Principal-block subspace moments

Let s<=t, n=s+t, s>=4, 1<=j<=floor(s/2), Q uniform in O(n,2), b=nullity(Q[1:s,1:s]). Embed a j-frame in the first s coordinates; it is automatically regular in n dimensions. Its image under Q is uniform among regular n-frames with the same Gram matrix. The event that the image lies in the last t coordinates counts F_t(H), since every independent frame supported there is regular in n dimensions. Thus

E [b choose j]_2 = (1/|GL_j|) sum_H F_s(H) F_t(H)/R_n(H).

With x=2^(2j-t)<=1 and delta_n<=x/12, division of the count bounds gives relative error at most 2x compared to

[s choose j]_2 2^(-sj).

## 4. q-Bonferroni and constants

The partial q-binomial sum at level J has sign (-1)^J for every positive b, so adjacent levels bracket the zero-nullity probability. The absolute coefficient of the iid comparison moment is at most

gamma^(-1) 2^(-j(j+1)/2) < 4*2^(-j(j+1)/2).

The summed moment error is at most

8*2^(-t) sum_(j>=1) 2^(-j(j-3)/2) < 43*2^(-t),

so 44*2^(-t) is safe. At J=floor(s/2), the bracketing gap is at most 4*2^(-J(J+1)/2) <=16*2^(-s); the last inequality includes s=5, its worst small case. The difference of the finite iid nonsingularity probability and gamma is at most 2^(-s). Therefore

|P(Q[1:s,1:s] invertible)-gamma| <=64*2^(-s).

For s<4 the same displayed bound is trivial because its right side exceeds one.

## 5. Change of measure and final estimate

Every labelled binary self-dual length-2n code contains the all-ones vector. Their number is product_(j=1)^(n-1)(2^j+1). A code with its first half an information set has a unique systematic generator [I Q] with Q in O(n,2).

If mu is uniform over all codes, p_n is the probability of this event, I(C) counts matched transversals that are information sets, and nu is obtained from uniform Q followed by independent swaps in each matched pair, then exactly

nu(C)/mu(C)=I(C)/(2^n p_n).

Also E_mu I=2^n p_n, and the normalized second moment is

E_mu I^2/(E_mu I)^2 = E_(K~Bin(n,1/2)) a_(n,K)/p_n.

The group orders give p_n>=gamma>1/4. Since 2^(-min(K,n-K))<=2^(-K)+2^(-(n-K)), the upper variance estimate is

Var_mu(I/E_mu I)<=512*(3/4)^n,

and hence total variation is at most 8*sqrt(2)*(sqrt(3)/2)^n. For small n this bound is valid but vacuous.

## 6. Closest external sources checked

* Parametrization of self-dual codes by orthogonal matrices, 2007, DOI 10.1016/j.ffa.2006.05.001. Gives transitivity of O(2n,2) on binary self-dual codes and systematic orthogonal constructions. Do not claim first parametrization or first group sampler.
* Martin R. Albrecht, Benjamin Bencina, Russell W. F. Lai, Algorithms for Sampling Self-Orthogonal and Totally Self-Orthogonal Codes in Odd Characteristic, arXiv:2610.08664. Gives odd-characteristic exact samplers; not our binary pair-swap statement.
* Keita Ishizuka, Uniform Sampling of Linear Codes with Prescribed Hull Dimension, arXiv:2611.03578v2, 25 November 2026, https://arxiv.org/html/2611.03578v2. Gives exactly uniform samplers for arbitrary hull dimension in all characteristics, expected O(k^2 N+k log q) field operations, through isometry-group orbits. Full text contains no 'swap' or 'information set' match. Its section 7 and appendix independently confirm the characteristic-two group decomposition used above. This must be acknowledged as a stronger result for exact sampling in general; the contribution here is exponential ensemble equivalence under the particular small coordinate randomization and transfer of all pair-swap-invariant statistics.

No claim of exhaustive global novelty follows from these searches.


## 7. Final review addendum (29 November 2026)

I compared these notes with the final-stage `paper.tex`, including its extension from all n pairs to an arbitrary prescribed set J of t pairs. The earlier use of t as a complementary block dimension in section 3 of these notes is local notation; the paper uses u for that dimension, avoiding conflict with the number of randomized pairs.

The following main claims were independently checked:

* The exact partial-swap likelihood I_J/(2^t p_n), its second-moment identity, and the principal-block estimate. The sharper displayed upper bound in the paper is valid: TV <= min(1, 8*(3/4)^(t/2)*sqrt(1+2^(t-n))). In particular the claimed weaker 8*sqrt(2)*(sqrt(3)/2)^t bound is valid uniformly over n>=t.
* The invariant-statistic transfer statement. Its applicability requires invariance under the permitted pair swaps; the paper correctly states this requirement and makes no fixed-dimension assumption on the statistic's range.
* The unswapped-coordinate obstruction. Counting totally isotropic r-planes gives limiting Gaussian-binomial moments 2^(-tr)/|GL_r(F_2)|; finite inversion brackets justify the limit Gamma_t for zero intersection. This proves the fixed-t lower bound and the necessary-and-sufficient condition t(n)->infinity.
* The exact fixed-t residual profile. The positive-part likelihood identity is valid, I_J is invariant under the permitted swaps, and the prescribed top-block count proves convergence of Q[J] to an independent-entry t-by-t binary matrix for fixed t. The displayed D_0, D_1, and D_2 formulas follow from the stated finite histograms.
* The direct large-kernel upper bound and the full-support transversal argument. The finite symplectic containment factors and the powers of two in the tail estimate cancel as stated. The independent-representative induction establishes reachability for every fixed pairing.

The paper's even-dimensional regular-frame proof now uses a simpler argument than section 1 of these notes: append an orthogonal unit coordinate and that coordinate as an additional frame vector, then restrict the odd-dimensional extension that fixes it. I checked this argument; augmented regularity and the restriction step are valid.

### Implementation consistency

The sampling description matches `code/sample_codes.py`. It samples uniform coefficient vectors in the current complement, rejects vectors of even norm, and rejects the characteristic vector only in odd remaining dimension greater than one. The basis update computes the orthogonal complement, and the characteristic-vector update is XOR with the accepted row. The minimum acceptance probability is 3/8. Uniform completion counts justify the exact orthogonal law under independent unbiased random bits.

The graph generator is [I|Q]; permitted pair swaps are independent fair decisions, not a requirement that exactly t coordinate exchanges occur. The exact-uniform comparator uses a uniform O(2n,2) matrix to map the fixed code generated by e_i+e_(n+i). The seeded implementation supplies reproducible experiments. Structural checks are correctly distinguished from proof of distributional uniformity.

No remaining substantive mathematical or implementation inconsistency was found in the claims checked. This is a session-internal independent review, not external peer review or a proof-assistant verification. The review does not independently certify the repository's imported Poisson assertions, and the paper correctly treats their transfer conditionally. It also does not certify publication priority.
