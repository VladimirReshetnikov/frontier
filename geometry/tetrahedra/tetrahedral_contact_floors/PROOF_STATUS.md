# Completed proof status

## Theorem

    9/2 <= v_* <= (3615384375/8139434)^(1/3)
               = 7.629921860107262296945322636086...

All required mathematical reductions and proof computations are complete.
The exact extremal value is not determined.

The new parameters are beta=13/5, e=69/1000, Gamma=2069/1000, and
theta=8139434/4959375. The latest cubic-amplification input's endpoint is
7.629994853874368535..., so this result is strictly stronger, by
0.0000729937671062385473.... The earlier depth-profile input has endpoint
7.630067850434815548.... The exact threshold gain over the latest input is
1168/24796875>0. Its 146 finite-dependency files are byte-identical to ours.

## New exact analytic proof

The full geometry contains 29 closed bands and 51 cases: seven unsplit,
twenty-two low-second-depth, and twenty-two high-second-depth cases.
All 94 distinct active rational duals pass primary and independent checks.
Their contradiction margins exceed 3/10^7 and their total-sum monotonicity
margins exceed 16/25.

The moving floor families are explicitly nonnegative, nondecreasing, and
1-Lipschitz in the actual sum L. Endpoint freezing is justified by the
nonnegative weight difference (0, Delta-eta, eta), with 0<=eta<=Delta.
Independent review reconstructs the floor families as maxima of affine
functions, verifies closed case coverage including ties, and checks all
clipped deficit endpoints and branch-specific common shifts.

The product proof uses 32 distinct envelope/pair parameter sets. Their
204 triple-product interval cells and 223 pair-product interval cells contain
9,384 and 4,237 nonnegative Bernstein coefficients, respectively. Repeated
branch records contain 318 and 373 cells. Independent rational interpolation
reconstructs the polynomial identities and Bernstein arrays.

All 816 exact deficit-box vertices pass. The minimum value of
16 product_i U_i - theta^4 is approximately 0.0016997728043069227 and is
strictly greater than 1/600. Separate concavity proves the entire boxes.
The full quadratic and cubic row terms remain separately affine.

Both scalar implementations agree exactly. The pair margin is zero at the
chosen endpoint, while the actual contraction is strictly smaller than its
upper bound because D_original>Gamma. The remaining three scalar transfer
margins are positive. Exact integer cubes enclose the upper endpoint between
7.629921860107262 and 7.629921860107263.

The integrated replay result is `verification/check_all_completed.json`.
It verifies the interfaces between every layer. All acceptance calculations
use integers or arbitrary-precision rational numbers. Numerical optimization
and illustrative plots are not proof premises.

## Supplied finite premise

The finite parameter tuple is

    41 25 16928 8192 16928

It gives theta0=41/25, D0=529/256, R0=35379/10000,
Rhat0=1854879/524288, tau0=236364902385199757/144115188075855872,
and C0=235747/500000.

The unchanged supplied source has SHA-256

    5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c

The complete supplied computation has:

| Counter | Total |
| --- | ---: |
| Root cases | 125 |
| Visited nodes | 19,699,686 |
| Accepted certificate leaves | 13,216,949 |
| Empty depth leaves | 3,492 |
| Binary subdivisions | 2,833,474 |
| Ternary subdivisions | 550,471 |
| Quaternary subdivisions | 3,095,300 |
| Leaves counted by defectleaves | 6,199,808 |
| Maximum depth | 35 |
| Unresolved cases | 0 |

Fresh source, parameter, native-range, complete-record, and independent
parameter-specific audits pass. They check the exact eight-line source
addition of nonnegative defect multipliers, the fixed-candidate/universal-tuple
quantifier order, continuous-domain coverage, source/log hashes, headers,
return codes, and both tree identities. The principal native arithmetic
envelope is less than 2^126, within signed 128-bit range.

The complete 1.64 native traversal was not rerun in this investigation.
The supplied selected independent case 124 is an additional single-case
check, not a second exhaustive proof. A preliminary weaker 1.637 computation
completed during this investigation, but is not a premise of the delivered
stronger result and is not substituted for the supplied 1.64 records.

## Limits of verification

Independent reconstruction of the new rational certificates and an independent
interface audit are completed. The finite solver is supported by source,
arithmetic, and complete-record audits, rather than an independently repeated
full traversal. The proof has not been formalized in a proof assistant.
No parameter optimality, extremal-body classification, or exhaustive
bibliographic priority is asserted.
