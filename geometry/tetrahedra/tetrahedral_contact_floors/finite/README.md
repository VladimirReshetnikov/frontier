# Inherited finite contact theorem at theta0=41/25

This portable package retains the complete finite computation from the newly
supplied `tetrahedral_convex_certificates.zip`. The full primary source, all 125
successful root records, run manifest and parameter audits are preserved. Fresh
record/arithmetic replays in the present work pass, as does an additional exact
parameter-specific recheck. The complete native traversal was **not** rerun in
the present work.

## Precise finite alternative

Set

    theta0 = 41/25,
    D0 = 529/256,
    R0 = 35379/10000,
    Rhat0 = 1854879/524288,
    tau0 = Rhat0^3/27
         = 236364902385199757/144115188075855872,
    C0 = 235747/500000.

The five cap rectangles, expressed in units of 10^-6, are

    (640000,512816), (512816,640000),
    (600650,561200), (561200,600650),
    (561300,561300).

Choose one rectangle independently for each complementary pairing
`(01,23)`, `(02,13)`, `(03,12)`. This yields 125 closed cap cases. Denote the
six resulting symmetric caps by c_ij. The domain consists of real variables
satisfying

    a0 >= a1 >= a2 >= a3 >= 0,  sum_i ai = D0,
    (1+ai)^2 <= 3 theta0,
    Yii = 0,  sum_{j!=i} Yij = 1+D0,
    max(0,ai+aj-cij) <= Yij
      <= aj + min(1,theta0/(1+ai)).

Put `Nij=Yij-aj` for i!=j. For the three indices i,j,k other than m, put

    Tm = Yij*Yjk*Yki + Yik*Ykj*Yji.

The verified conclusion is

    max_m Tm >= tau0
    OR
    sum_{i<j} max(ai*aj - Nij*Nji,0) >= C0.

This is an algebraic finite-domain theorem. Its invocation has `GN=DN`;
the generic support budget therefore specializes identically to
`ceil(2^20 R0)/2^20`. No analytic authorization of original geometric depth is
an assumption of this finite theorem. Such authorization and the reflected
contact transfer are separate parts of a geometric application.

The outward thresholds exceed the easier unrounded thresholds:

    tau0 = 1.640110980258289698... > theta0,
    C0 - (R0-1-D0) = 1/4000000 > 0.

## Completion evidence

All 125 roots complete successfully. The supplied record audit and the fresh
additional recheck agree on

    visited nodes:        19,699,686
    accepted leaves:      13,216,949
    empty leaves:              3,492
    binary splits:         2,833,474
    ternary splits:          550,471
    quaternary splits:     3,095,300
    defect leaves:         6,199,808
    maximum depth:                35
    unresolved cases:              0

The two complete-tree identities are checked separately at every root and
for the whole forest. Every exact header, cap rectangle, successful return
code, source hash, per-log hash, and root range is checked. Record accounting
is not a substitute for the continuous-domain and source-arithmetic proof.

## Source and arithmetic scope

The supplied primary source differs from the original primary engine only
by trying the additional nonnegative defect multipliers
`24,32,40,48,64` after the original candidate list. The same all-row-vertex
quantifier and exact capped-simplex depth minimization are retained.
The maximum corner weight remains 3 and maximum defect multiplier becomes 64.

With `Q=2^20` and `S=6Q`, an absolute, termwise principal bound is

    189936 * 10^6 * Q * S^3 < 2^126 < 2^127.

Separate checks cover the pure-defect stages, Cramer geometry, parameter
products evaluated before promotion, budget numerators and directed-division
corrections. These checks make the signed 128-bit computation exact at the
specified parameter tuple; no floating-point comparison accepts a branch.

Primary source SHA-256:

    5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c

Original primary source SHA-256:

    2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b

Full run-manifest SHA-256:

    cbd7472fb61ca4d4b498f163352c93327fe2d2ba8666331fd4b35b5faa70c017

`PROVENANCE.json` records the input archive hash and the hashes of all files
copied byte for byte. `SHA256SUMS` covers this portable package.

## Reproduce the fast audits

Use Python 3 with assertions enabled. From this package directory:

```sh
python3 code/audit_finite_parameters.py 41 25 16928 8192 \
  --source code/verify_contacts.cpp --output arithmetic_replay.json
python3 code/audit_records.py verification/primary \
  --source code/verify_contacts.cpp --output records_replay.json
python3 code/recheck_finite_1640.py --source code/verify_contacts.cpp \
  --records verification/primary --output independent_recheck.json
```

The first two commands reproduce the supplied audits. The third is an
additional parameter-specific recheck prepared in the present work. These
commands do not traverse the full search forest.

## Optional fresh native replay

A complete replay requires a C++17 compiler supporting signed `__int128` and
an empty output directory. Do not disable assertions.

```sh
python3 code/run_finite.py --workers 8 --output verification/fresh_replay
python3 code/audit_records.py verification/fresh_replay \
  --source code/verify_contacts.cpp --output fresh_record_audit.json
```

The runner fixes the intended parameter tuple
`41 25 16928 8192 16928`. A partial run, nonzero exit, unresolved cell,
resource limit, or failed assertion is not a universal certificate.

## Selected independent record

The source and selected independent case 124 record supplied with the new
report are preserved under their original paths. Its theorem has weaker
thresholds: corner threshold theta0 or raw defect threshold R0-1-D0. It is
only one of 125 roots and is not an independent proof of the full primary
outward-threshold theorem. See `verification/FINITE_ONLY_SCOPE.md` for the
precise distinction. This selected record is not needed for the primary
finite premise used in the present paper.

## Excluded explorations

Earlier attempted fresh runs at 1.637 and 1.638 were stopped when this stronger
complete input arrived. None of their partial records is included as a
premise or contributes to this package's 125-case coverage. The new
`(0,1,1,2)` corner-weight family remains a separate research idea; it is not
silently combined with the supplied 1.64 source or its execution records.
