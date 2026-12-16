# Proof status and exact dependencies

## Established endpoint

\[
\frac92\le v_*\le
\left(\frac{2008546875}{4521778}\right)^{1/3}
<7.63.
\]

Independent exact cube comparisons give

\[
7.629994853874368<U<7.629994853874369.
\]

The lower endpoint follows from a separate determinant proof for the
cube and affine invariance for parallelepipeds.

## New analytic theorem

The frozen parameters are

\[
\theta=\frac{13565334}{8265625},\quad
e=\frac{689}{10000},\quad
\Gamma=2+e=\frac{20689}{10000}.
\]

The certificate proves that every hypothetical counterexample
\(r^3<27\theta\) has original total depth strictly greater than
\(\Gamma\). It contains 63 closed depth intervals, 126 rational
diagonal certificates, 1,008 amplification vertices, and 376 polynomial
cells. All 10,573 recorded Bernstein coefficients pass. The independent
checker reconstructs 10,827 coefficients at the proved degree bounds
and matches every recorded coefficient.

The minimum rational dual margin exceeds \(69/10^8\).
The minimum full-cubic vertex margin is

\[
\frac{3536028445286850697795788968444002958952548589831681702939}
{6118045725078125000000000000000000000000000000000000000000000}
>\frac{577}{10^6},
\]

attained on the depth interval \([413/400,207/200]\).

The analytic parameter SHA-256 is
**3d15c4ff3a1aded715e4936efbcf4a88922f883ebec5196e621b01133c36f291**.

## Exact transfer

The supplied finite base is
\(\theta_0=41/25,\ D_0=529/256,\ R_0=35379/10000\).
The scalar endpoint is chosen exactly:

\[
\theta=\frac23+\frac{\Gamma}{D_0}\left(\theta_0-\frac23\right).
\]

The paired margin is zero at \(\kappa=D_0/\Gamma\), while the actual
factor satisfies \(\lambda=D_0/D_{\rm orig}<\kappa\). This supplies
the strict inequality required in the real counterexample.
The other three transfer margins exceed, respectively,
\(144/10^6,\ 3229/10^5,\ 369/10^6\).
Both scalar implementations pass.

The below-7.63 statement has the exact algebraic witness

\[
(763/100)^3-\frac{2008546875}{4521778}
=\frac{2032027883}{2260889000000}>0.
\]

The strict improvement over the latest input lies between
\(0.000072996560446\) and \(0.000072996560448\).

## Supplied finite premise

All 125 roots of the supplied theorem pass. The complete record set
contains 19,699,686 visited nodes, maximum depth 35, and zero unresolved
cases. All 146 files in the finite package are preserved unchanged.
The source, exact constants, native arithmetic, 95 added candidate pairs,
all root ranges, all log hashes, terminal states, and tree identities
are freshly checked. The additional current auditor verifies all
138 provenance entries and 145 checksum entries without importing
the supplied auditors.

The primary source SHA-256 is
**5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c**.

The run-manifest SHA-256 is
**cbd7472fb61ca4d4b498f163352c93327fe2d2ba8666331fd4b35b5faa70c017**.

The native finite traversal is inherited from the latest attachment,
not freshly rerun. The selected independent case-124 record has
weaker thresholds and does not constitute a second exhaustive proof.
It is not needed to strengthen the supplied primary theorem.

## Continuous coverage and independence

The analytic proof uses convex duals and exact Bernstein coefficients
on closed intervals. The full cubic row polynomials remain affine
in each individual deficit, and their positive product has a separately
concave logarithm. The minimum therefore occurs at one of sixteen
vertices on each box.

The finite proof uses outwardly rounded row polygons and complete
closed subdivisions of the depth/contact domain. One fixed separating
combination must pass every row-vertex tuple and the full capped depth
simplex. The candidate is not chosen separately at individual vertices.
No numerical sample grid replaces continuous-domain coverage.

The independent analytic implementation imports no primary verification
code. The two scalar implementations use distinct integer root
algorithms. The additional finite inventory/record audit is independent
of the supplied auditors, but is not a second exhaustive implementation
of all finite leaf proofs.

## Trust boundary

The proof trusts the reviewed mathematical reductions and implementations,
Python integer and rational arithmetic, the C++ compiler and explicitly
audited native arithmetic, and the supplied recorded execution.
Hashes identify files; they do not prove the mathematical meaning of
their contents. No Lean, Rocq, or other proof-assistant formalization
is claimed.

All nine steps in the packaged replay pass; see
**verification/replay/summary.json**.
The additional excursion-depth relation and optional concave-quadratic
extension in the paper are not used in this certificate.
The exact value of \(v_*\), its extremizers, and the equality
\(v_*=9/2\) remain undetermined by this work.
