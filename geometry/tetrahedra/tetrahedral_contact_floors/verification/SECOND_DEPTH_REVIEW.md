# Independent review of the second-largest-depth split

Let the original supporting depths be relabeled in descending order,

    a=alpha_0 >= b=alpha_1 >= alpha_2 >= alpha_3 >= 0,
    2 <= D=sum alpha_i <= Gamma=2+e,
    a in [A,B].

Set t(s)=min(1,theta/(1+s)). At an actual contact c_i,

    x_j(c_i) <= alpha_j+t(alpha_i),
    x_j(c_i) >= alpha_j+alpha_i+1-theta,
    x_j(c_i) >= alpha_j+1+alpha_i-2t(alpha_i).

These are the same one-contact and individual-excursion implications already
proved for the original body. They do not impose an unjustified constraint on
a contracted auxiliary body.

## The two closed cases

Fix a rational threshold s>=0.

**Low second depth, b<=s.** Every j!=0 has alpha_j<=b<=s. Because a>=A and t
is nonincreasing,

    x_j(c_0) <= s+t(A).

The new distinguished cap is therefore the minimum of this value and its
existing maximum-depth cap. Its old lower floor remains valid.

There is also a useful **common lower floor for every actual-contact row**.
For any distinct indices i,j, the complementary two depths sum to at most
the two largest depths, so

    alpha_i+alpha_j = D-alpha_k-alpha_l >= 2-B-s.

At c_i the individual-excursion inequality gives

    x_j(c_i) >= alpha_i+alpha_j+1-theta >= 3-B-s-theta.

Consequently the low branch permits the common floor

    rho_common=max(0,3-B-s-theta)

in every row, including the deepest row. This can strengthen the common
diagonal bound itself, not merely the distinguished deficit. It remains
valid for all depth ties and every ordering of the contact coordinates.
Combining it with another independently proved floor by taking their maximum
is sound. The same argument without the second-depth split gives the weaker
unconditional common floor max(0,3-2B-theta).

**High second depth, b>=s.** Every j!=1 has alpha_j<=a<=B, while t(b)<=t(s),
so

    x_j(c_1) <= B+t(s).

The second-row cap is the minimum of this value and the common contact cap.
Dropping the nonnegative alpha_j in the two lower bounds gives

    x_j(c_1) >= rho_1
      :=max(0,1+s-theta,1+s-2t(s)).

The function 1+b-2t(b) is increasing, which justifies substituting b>=s in
the last bound. The deepest row still has its original distinguished cap
and floor. Thus the high case forces two independently certified diagonal
improvements.

The cases cover all b and overlap at b=s. Depth ties create no gap: any
consistent descending relabeling may be used, and both coordinate indices
still have the stated depth inequalities. Feasibility of a proposed extreme
contact-weight vector is not required; the signed reciprocal identity from
the earlier review proves the necessary tangent bound directly.

The actual second depth also satisfies

    (2-B)/3 <= b <= min(B,Gamma-A).

These bounds can identify empty branches or restrict parameter discovery,
but they are not needed for the two-case covering argument.

## Deficit boxes

For a common tilted-diagonal bound d, let d_low be the strengthened deepest
bound in the low case, and let d_star,d_second be the deepest and second-row
bounds in the high case. The valid boxes are

    low:  delta_0 >= max(0,d-d_low),  delta_1,delta_2,delta_3 >= 0;
    high: delta_0 >= max(0,d-d_star), delta_1 >= max(0,d-d_second),
          delta_2,delta_3 >= 0;

with upper bound d on every coordinate. Each branch may use its own common
diagonal bound d and hence its own shifted coordinates, product envelope,
pair envelope, and deficit box. In particular, the low-branch common floor
can authorize a smaller d than the high branch uses. All formulas within a
branch must use that branch's common d consistently.

A separately certified distinguished bound may be weaker than the common
bound. Then its effective diagonal cap is min(d,d_special), equivalently its
lower deficit is max(0,d-d_special). No positive deficit may be inferred from
a negative difference. A box with zero distinguished lower deficit is still
valid if its own vertex inequalities pass. The common theorem itself remains
available to the distinguished rows.

The same positive, separately affine row formula and sixteen-vertex argument
apply to each box. No assumption about independent realizability of the
individual extremal contacts is made: enlarging the simultaneous geometric
domain to a rectangular box is safe.

## Retaining the actual total depth in the floors

The lower bounds can be strengthened by retaining D=L-1 until the dual
comparison. They should **not** be described as constant floors valid at every
L. Put Lstar=3+e and Dstar=2+e. For any nonnegative floor family rho(L) that is
nondecreasing and 1-Lipschitz on 3<=L<=Lstar, write rho_star=rho(Lstar).
For sorted tilted coordinates, the signed reciprocal identity gives

    sum actual_w_j/p_j
      >= M/p_1+(L-M-rho(L))/p_2+rho(L)/p_3.

Define the frozen vector omega_star=(M,Lstar-M-rho_star,rho_star).
With DeltaL=Lstar-L and Deltarho=rho_star-rho(L),

    omega_star-omega(L)=(0,DeltaL-Deltarho,Deltarho).

Both nonzero entries are nonnegative and sum to DeltaL because
0<=Deltarho<=DeltaL. Since every p_j>=ell,

    sum omega_star_j/p_j
      <= sum omega_j(L)/p_j+DeltaL/ell
      <= 3-beta*d_i+DeltaL/ell.

This is exactly the frozen-weight upper bound required by the existing
convex-dual argument. Its rational certificate, residual correction, and
monotonicity test therefore remain unchanged. The frozen weights must be
nonnegative; the exact checker verifies this. The upper cap M is held fixed
throughout this comparison and must dominate the actual upper cap at every
L<=Lstar.

Here are the retained-depth floor families implemented by the final generator.
Write f(u)=1+u-2t(u), and let x_+=max(x,0). All formulas below use the **actual**
D=L-1; the certificate data store their values at Dstar.

- Common floor: Rcommon(D)=max(0,D+1-2B-theta).
- Deepest floor: Rdeep(D)=max(0,P(D),f(A)+(D-3B)_+), where

      P(D)=min_{a in [A,B]} max(a,D-2a)+1-theta
          =max(A+1-theta,1+D/3-theta,1+D-2B-theta).

- Low-branch common floor:

      Rlow_common(D)=max(Rcommon(D),D+1-B-s-theta).

- Low-branch deepest floor:

      Rlow_deep(D)=max(Rdeep(D),Rlow_common(D),
                      1+A-theta+(D-B-2s)_+,
                      f(A)+(D-B-2s)_+).

- High-branch second-row floor:

      Rsecond(D)=max(Rcommon(D),0,
                    1+s-theta+(D-3B)_+,
                    f(s)+(D-3B)_+).

Each formula is a maximum of affine or positive-part expressions with slopes
between zero and one. For P, minimizing max(a,D-2a) puts a at D/3 clamped to
[A,B], giving the displayed maximum of three affine expressions. Thus all
families are nondecreasing and 1-Lipschitz. Equivalently, taking a pointwise
minimum over a fixed index set preserves these two properties when every
member has the same bounds.

The extra low-branch terms use alpha_j>=max(0,D-B-2s) at c_0, since its two
other nonmaximal depths are at most s. The high-branch second-row terms use
the universal alpha_j>=max(0,D-3B). Combining these depth lower bounds with
the pair and one-contact inequalities proves the corresponding formulas.

The generator may choose a smaller rational endpoint floor r<=R(Dstar).
This is valid by using the actual family rho(L)=min(r,R(L-1)): it remains
nonnegative, nondecreasing and 1-Lipschitz, is a valid lower floor, and equals
r at Lstar. Merely asserting a constant floor r at all smaller L would be
invalid in general; this clipped-family interpretation supplies the needed
proof.

The current primary and independent two-depth checkers were reviewed against
these formulas. Their cap/floor bounds, closed branch coverage, and clipped
deficit conversion agree with the geometric derivation. A stale prose comment
in the independent checker referred to the old breakpoint 2/3; its implemented
calculation correctly uses Dstar/3 and the author has been notified.

## Optional further floor

Since every depth is at most B, alpha_j>=max(0,2-3B). This can be added to
both nontrivial terms defining rho_1. It is zero in the critical bands near
a=1, so it is unnecessary for the main improvement there.

## Tilt variation and exploratory check

The four tilted maximizers may be selected after determining a depth band
and branch. A different positive beta in a different band or branch is
therefore mathematically legitimate, provided the complete row, coordinate,
envelope, pair, and vertex certificates for that beta are supplied. There is
no need for one set of maximizers to work simultaneously for mutually
exclusive branches. A common beta simplifies the presentation when it already
provides comfortable exact margins.

Independent floating-point exploration at a in [1,1.025], s=0.85, e=0.0692,
and the exact paired-transfer target suggested beta around 2.4--2.5 as a
slight improvement over beta=2.6. The gain in the minimum fourth-power margin
was only about 0.0009. This is smaller than the second-depth split's main
effect and does not justify complicating the proof unless the final target
needs that extra margin. The exploratory results in
`verification/beta_exploratory.json` are not proof certificates.

No soundness issue was found in the two-case geometric construction.
