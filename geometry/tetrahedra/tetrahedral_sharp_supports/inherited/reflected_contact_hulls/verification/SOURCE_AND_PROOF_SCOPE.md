# Source provenance and proof scope

The complete primary traversal for theta=327/200 uses a byte-for-byte copy of
the attached coupling report's primary `verify_contacts.cpp`. Its SHA-256 is
2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b. All new
commands, parameter values, compiler information, execution times, log hashes
and return codes are recorded in `primary/run_manifest.json`.

The mathematical change is the strengthened depth premise. The supplied
compatibility report proves d <= e - 2e^2/11 when theta <= 4107/2500 and
0 <= e <= 7/100. The supplied coupling report's common-shift gap proof applies
to that diagonal bound, allowing D=16922/8192 at theta=327/200. All rational
specializations are checked in `constants.json`.

The new result requires every case from 0 to 124. The new driver executes one
case per process invocation, using at most the requested worker count. A
partial run, selected-case diagnostic, preliminary larger threshold or
record audit by itself does not establish the universal finite assertion.
Only the complete successful primary forest supplies full domain coverage.

The source performs exact integer comparisons over continuous real depth
boxes and outer contact polygons. It does not round unknown geometric
coordinates to samples. For each accepted nonempty leaf a single polynomial
must be nonnegative at every complete row-vertex tuple and its exact affine
depth minimum. Direct coupled interval defects are separate valid necessary
inequalities. Empty branches are rejected by necessary conditions. Every
subdivision is closed, so boundary configurations remain covered.

The independent checker is inherited from the same package, with its
analytic startup check updated from coefficient 3/20 to 2/11. Its finite
engine is unchanged, and the limited edit is verified by reversing it and
checking the original SHA-256. The new native replays cover cases 42 and 124;
the new completed GMP replay covers case 124. All recorded counters agree
between native and GMP arithmetic for case 124. The independent summary
verifies that agreement and states the exact selected-case scope. These checks
do not replace complete coverage of the primary forest.

The programs are not formalized in Lean, Rocq or another proof assistant.
The mathematical proof rests on the stated geometric reductions, exact
source semantics, audited integer ranges and completed execution records.
