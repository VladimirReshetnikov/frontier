# Independent review: schedule-uniform small-ball lemma

## Verdict

The proposed compactness argument is valid. Its exact hypotheses and a complete
proof follow. It establishes an epsilon uniform over all nonconstant real
polynomial schedules, but not a finite observation horizon uniform over those
schedules. This is a genuine distinction: schedules P(n)=a n with a tending to
zero can remain arbitrarily close to a constant over any prescribed finite
observation interval.

## Abstract version

Let I be a countably infinite index set, Omega=T^I with its compact product
topology, and Lambda=Z^(I) its character lattice (finite-support integer
vectors). For primitive v in Lambda\{0}, let M_v be all probability measures
whose Fourier coefficients vanish outside Z v. Equivalently they are invariant
under translations by ker(z -> z^v). Put

    M={Haar_Omega} union union_v M_v.

Let F:Omega->R be continuous. Assume that for infinitely many indices p,

    F(z)=f_p(z_p)+F_p(z_(I\{p})),

where f_p is a nonconstant real-analytic function on the circle and F_p is
continuous. Then

    lim_(epsilon down to 0) sup_(mu in M, c in R)
          mu{|F-c|<=epsilon}=0.

The same conclusion holds simultaneously for any fixed finite family of
functions satisfying these hypotheses.

## Compactness proof

The space of probability measures on Omega is compact and metrizable in the
weak topology. Suppose mu_j in M converges weakly to mu. For each lattice
character h, its Fourier coefficient is a continuous function of the measure.
If all nonzero Fourier coefficients of mu vanish, uniqueness of Fourier
coefficients (or Stone-Weierstrass on cylinder trigonometric polynomials) gives
mu=Haar.

Otherwise choose h!=0 with muhat(h)!=0. Then muhat_j(h)!=0 for all sufficiently
large j. Hence mu_j is not Haar and belongs to M_(v_j) with h in Z v_j. There
is just one primitive integer line containing h, so, up to sign, all these v_j
equal a fixed v. Since every Fourier coefficient outside Zv vanishes for these
mu_j, the same holds at the limit. Thus mu in M_v. The union M is closed and
therefore compact. This proof avoids any ambiguity about subsequences or the
possible repeated choice of generators.

## Atomlessness proof

Fix mu in M_v, and choose a witnessing p outside the finite support of v.
The entire p-coordinate circle is a subgroup of ker v, so mu is invariant
under rotating z_p independently. It follows that mu is the product of Haar
measure in coordinate p and its marginal on the other coordinates. One can
verify this first on products of continuous cylinder functions and then use
density, or disintegrate the measure.

For every fixed value of the other coordinates, the equation F(z)=c is
f_p(z_p)=constant. A nonconstant real-analytic circle function has only
finitely many points in any level set: an infinite level set would have an
accumulation point and violate analytic uniqueness. The conditional probability
is therefore zero, and Fubini gives mu{F=c}=0. Haar is treated in exactly the
same way. Thus every pushforward F_*mu is atomless.

## Uniformity proof

Assume the uniform conclusion fails. Then some delta>0, epsilon_j->0,
mu_j in M, and c_j in R satisfy

    mu_j{|F-c_j|<=epsilon_j}>=delta.

Since F is bounded, all relevant centers lie in a fixed compact interval.
After passing to subsequences, mu_j->mu in M and c_j->c. For each eta>0, the
sets {|F-c_j|<=epsilon_j} eventually lie in the closed set {|F-c|<=eta}.
The Portmanteau theorem gives

    delta <= limsup_j mu_j{|F-c|<=eta} <= mu{|F-c|<=eta}.

Let eta decrease to zero. Continuity from above gives delta<=mu{F=c}=0,
a contradiction. A fixed finite family is handled by taking the minimum of
its finitely many epsilon values.

## Why polynomial phase limits belong to M

For a nonconstant real polynomial P(X)=a_0+...+a_d X^d, consider

    z_p(n)=exp(-i P(n) log p).

For h in Lambda, write r_h=product_p p^(h_p)>0. Its empirical Fourier
coefficient is the average of exp(-i P(n) log r_h). By Weyl's theorem it tends
to zero if one nonconstant coefficient a_j log r_h/(2pi) is irrational. If
all are rational, the nonconstant polynomial phase is periodic modulo one,
so the coefficient has a limit given by a finite period average times the
constant phase.

All empirical Fourier coefficients therefore converge. Compactness of the
measure space plus Fourier uniqueness gives a unique weak limit mu_P.
Its possible nonzero coefficients lie in the subgroup

    H_P={h: a_j log r_h/(2pi) in Q for every j>=1}.

This subgroup has rank at most one. Indeed choose a_j!=0. If h,k are nonzero
members, both a_j log r_h/(2pi) and a_j log r_k/(2pi) are nonzero rationals.
Their ratio is rational, so log r_h/log r_k is rational. Unique prime
factorization implies h and k are rationally proportional. H_P is contained
in the primitive integer line through any nonzero member. Thus mu_P belongs
to M. If H_P={0}, its limit is Haar.

The phase minus sign is irrelevant; the proof also allows a fixed translation
of the torus and schedules P(n) tending to negative infinity.

## The exact uniform-in-schedule empirical statement

For every delta>0 there exists epsilon>0 such that, for every nonconstant real
polynomial P,

    limsup_(N->infty) sup_(c in R) (1/N)
       #{1<=n<=N: |F(z(P(n)))-c|<=epsilon} <= delta.

One can justify the supremum over centers as follows. The pushforward empirical
measures converge weakly to the atomless F_*mu_P. Their distribution functions
therefore converge uniformly to the continuous limiting distribution function.
Consequently the probabilities of all closed intervals of fixed radius epsilon
converge uniformly in the center. The limiting concentration is bounded by the
compactness lemma. Alternatively use a slightly larger radius and a finite
cover of the compact range of F, followed by Portmanteau.

This does not assert one N_0 working for all P. For a fixed P, the usual
definition of limsup gives a suitable horizon depending on P.

## Applicability to primitive Dirichlet packets

At sigma>1, the difference of log absolute values of two packet Euler products
is a uniformly absolutely convergent sum of local real-analytic circle
functions, so it has the required additive continuous form. Distinct primitive
characters, induced to a common modulus Q, remain distinct characters of
(Z/QZ)^*. Their linear independence means that a nonzero packet multiplicity
difference has some residue class a with nonzero trace coefficient. Dirichlet's
theorem supplies infinitely many primes p congruent to a modulo Q. At each
such prime, the first local Fourier coefficient is nonzero, making f_p
nonconstant. Deleting any fixed finite set of Euler factors leaves infinitely
many witnesses.

For imprimitive packets, distinct presentations can differ by only finitely
many Euler factors, so the primitive-packet qualification or an explicit
infinite-witness hypothesis is essential. The argument establishes existence
of epsilon; it does not itself supply a numerical or effective bound.
