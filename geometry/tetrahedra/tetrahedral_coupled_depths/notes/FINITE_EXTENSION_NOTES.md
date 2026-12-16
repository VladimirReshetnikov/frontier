# New finite contact alternative: parameter extension

## Certified constants and completed execution

Use the unchanged primary verifier, SHA-256
`2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b`, with

```
FIRST LAST 819 500 16930 8192 16930
```

The fixed domain has theta0 = 819/500 = 1.638 and total depth
D0 = 16930/8192 = 8465/4096 = 2.066650390625.
The outward support bound is R0 = 35364/10000 = 8841/2500.
With Q=2^20, the actual corner threshold is

```
Rhat = 3708185/1048576
 tau = Rhat^3/27
     = 50989902134245231625/31128880624384868352
     = 1.6380255605562056084222290454601...
```

The defect threshold is C0=469750/10^6=1879/4000 and
C0-(R0-1-D0)=1/2560000>0.

The five cap rectangles have denominator 10^6:

| index | first | second |
| --- | ---: | ---: |
| 0 | 638000 | 511540 |
| 1 | 511540 | 638000 |
| 2 | 598850 | 559675 |
| 3 | 559675 | 598850 |
| 4 | 559700 | 559700 |

The exact cap derivations, all arithmetic envelopes, Cramer determinants,
case decoding, and expected headers are in `verification/completed_finite_audit.json`.
`finite/audit_new_finite.py` is a parameterized version of the independent arithmetic
and full-record audit supplied with sharp-supports. It imposes GN=DN, so its
support budget is constant and there is no analytic depth hypothesis in the
finite assertion. It can audit other allowed parameter choices as exploratory
computations, but this note concerns only the stated tuple.

## Statement

For sorted nonnegative depths a_i summing to D0, and one of the 125 cap
patterns from the above table, suppose Y_ii=0, rows sum to 1+D0, and

```
(1+a_i)^2 <= 3 theta0,
max(0,a_i+a_j-c_ij) <= Y_ij <= a_j+min(1,theta0/(1+a_i)).
```

Put N_ij=Y_ij-a_j. The same finite alternative is asserted: some cyclic corner
T_m is at least tau, or sum_(i<j)(a_i a_j-N_ij N_ji)_+ is at least C0.
All 125 root computations have completed successfully. The unchanged
acceptance argument therefore proves this finite assertion. The complete
record audit rejects a partial execution or failed range.

## Why the parameter change is sound

The geometry and branching structure are independent of the particular
rational constants. We require 1<theta0<2, D0<2.1, 1+D0<3.1, Rhat<4, and
GN=DN. These ranges hold. The broad principal signed-128 arithmetic bound
105000*10^6*Q*(6Q)^3 < 2^125 still applies. All initializer expressions and
nonpromoted 64-bit products are audited for the new actual numerators.
The increased depth is genuinely part of the theorem, rather than merely
changing a number in the transfer: all 125 roots are traversed again.

The row polygons are closed outer relaxations of real domains, with exact
vertices on scale 6Q. Every accepted residual is affine in depths and
separately affine in complete rows. For a fixed nonnegative multiplier
candidate, the universal tuple loop and exact fixed-sum depth minimization
therefore certify a whole closed cell. All domain splits include boundary
ties, and unresolved cells cause failure. This is a continuous-domain
computer-assisted proof, not finite point sampling.

## Examination of inherited code

The distinction between true contacts and tilted maximizing points is not
involved in this algebraic finite assertion. The caller supplies actual
reflected contacts when invoking it. Minimum-coordinate chambers select
mutually minimizing pairs, which form a matching. The signed matching defect
sum is bounded above by the sum of all positive pair defects. Candidate
multipliers are fixed before the universal loop over row vertices. In
particular, the code does not interchange existential and universal choices.

The cheap pure-defect bound maximizes each coordinate product at interval
corners. The main bound minimizes the remaining affine depth expression by
allocating fixed slack to least coefficients. Both are valid relaxations.
The determinant enumeration and every arithmetic range are retained from the
supplied audit and checked with the new constants.

## Explorations excluded from the proof

Selected unchanged-verifier tests passed at theta0=1.637 with old depth
16922/8192. Selected tests also investigate theta0=1.639 with depth
16938/8192. These tests are not complete finite proofs. An exploratory
source `verify_expanded.cpp` appends more valid multiplier candidates at
deep cells; it is not the source used for the full traversal or for the
stated theorem. Only the unchanged hash and the manifest recorded in
`finite/records/` count toward the new finite theorem.

## Completed execution and additional implementation check

All 125 roots passed with zero unresolved cases. The forest contains
24,204,127 nodes: 15,762,037 accepted leaves, 4,452 empty leaves,
4,509,637 binary nodes, 527,276 ternary nodes, and 3,400,725 quaternary
nodes. The maximum recursion depth is 43, and 7,873,849 leaves use the
defect branch. Both forest identities are checked exactly. The driver
recorded 710.349326133728 seconds with eight workers; running time is diagnostic.

`verification/completed_finite_audit.json` and its text log record the independent
arithmetic/domain/full-record audit. A selected fresh root 109 was compiled
with GCC undefined-behavior sanitization and passed without diagnostics.
Its complete output agrees with the native execution after removing only
the timing field. See `verification/case109_ubsan.log` and `verification/ubsan_case109_audit.json`.
This is an additional selected implementation check, not a second full
independent traversal or proof-assistant formalization.
