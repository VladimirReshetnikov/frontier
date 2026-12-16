# Independent finite-only checker: exact scope

`verify_independent_finite.cpp` differs from the supplied independent checker
only by its first comment and by replacing the old analytic startup lemma
with an explicit requirement `gn == dn`. The exact diff is included.
Its row enumeration, depth contraction, candidates, arithmetic expressions,
thresholds, and subdivision logic are unchanged.

The removed startup lemma authorized an original geometric depth by the
older coefficient `2/11`. That authorization is not needed to prove the
pure algebraic contact alternative when `GN=DN`; a geometric application
must separately establish its own depth authorization. This checker must
not be described as proving that analytic lemma for its chosen parameters.

## The independent assertion is slightly weaker than the primary one

Write `theta=tn/td`, `D=dn/dd`, and `R=rn/10000`, where `rn` is the least
integer whose ratio has cube at least `27 theta`. Both engines use the same
five cap rectangles and the same underlying closed contact hypotheses.
For `GN=DN` the independent engine certifies:

* at least one corner cycle sum is at least `theta`; or
* the sum of all positive contact defects is at least `R-1-D`.

The primary engine's assertion is stronger: it uses the outward thresholds
`tau = (ceil(2^20 R)/2^20)^3/27` and
`C = ceil(10^6 (R-1-D))/10^6`.
The independent source deliberately takes the minimum of its reflected
corner budget and `theta`; its direct interval-defect leaves use the
unrounded defect budget. Thus a selected independent success is a useful
independent check of the weaker assertion on that selected cap case. It
does not independently reproduce the primary outward threshold theorem,
and selected cases do not provide complete coverage of 125 roots.

The independent row bounds are still valid on this algebraic domain. The
root depth bound `a_i <= 5/4` follows from `(1+a_i)^2 <= 3 theta` and the
retained guard `theta < 27/16`. Its initial minimum-coordinate range
`[-1,1]` contains the actual minimum, because the pair caps imply
`N_ij >= a_i-cap_ij > -1`, while a row minimum is at most
`(1+a_i)/3 < 3/4`.

## Arithmetic scope

The inherited independent native envelope applies when its unchanged
startup bounds hold, including `td <= 200`, `dd <= 8192`, endpoint precision
18 or 19, `2 < D <= 2.07`, and `theta <= 4107/2500`. The finite-only mode
also requires `GN=DN`. The maximum native envelope from the inherited audit
is

`42372 * 10^6 * 200 * 2^19 * (6*2^19)^3 < 2^127`.

Do not silently remove a parameter-range guard merely to run a different
rational representation. A larger denominator requires a fresh arithmetic
audit, or an explicitly audited arbitrary-precision specialization. GMP
does not remove the need to audit the ordinary signed-64 row geometry.

## Build and example

```sh
g++ -O3 -std=c++17 code/verify_independent_finite.cpp -o independent_finite
./independent_finite 124 125 41 25 16928 8192 16928
```

This selected invocation was completed successfully in this work; its record is
`verification/independent_case124.log`, and its source, invocation and log hashes
are recorded in `verification/selected_replay_manifest.json`. A successful
all-125 run would be necessary for an independent full finite theorem. Any exception, unresolved cell, or nonzero return code is a
failed proof attempt.
