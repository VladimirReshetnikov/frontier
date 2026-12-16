# Exact finite contact certificate at theta = 327/200

This directory contains the frozen primary source, a separately implemented
checker, exact scalar and record audits, and the new execution records.
The full geometric reduction and final analytic transfer belong to the paper.

The fresh primary traversal completed all 125 root cases successfully in
1450.54 seconds with seven workers. Its record audit verifies 17,679,990
visited nodes, 11,866,343 accepted leaves, 3,586 depth-contraction empty
leaves, 2,525,693 binary subdivisions, 508,993 minimum-index subdivisions,
2,775,375 minimum-value subdivisions and maximum recursion depth 36.
There are no unresolved leaves. Accepted-leaf counts also include infeasible
row polygons detected within the proof routine.

## Fixed parameters

```
theta = 327/200
D = gapD = 16922/8192 = 8461/4096
R = 35343/10000
Q = 2^20
Rhat = 3705983/1048576
corner threshold = Rhat^3/27
defect threshold = 468627/1000000
```

The analytic support-depth check uses e = 269/4096 and
d = e - 2e^2/11. The exact authorized threshold is greater than 327/200.

The primary C++ source is byte identical to the source in the supplied
support-coupling archive. The new result uses new parameters and a fresh full
traversal. Its 125 root cases are continuous-domain boxes and polygon products,
not sample points.

## Fast audits

Run these commands with ordinary Python 3, with assertions enabled:

```sh
python3 code/audit_constants.py
python3 code/audit_records.py
python3 code/audit_independent.py
```

The first script checks analytic scalar specializations, cap coverage,
outward rounding and integer range bounds. The second requires all 125
successful primary logs, verifies their parameter headers, source/log hashes
and tree accounting. The third checks the selected independent native/GMP
records and the limited startup-only change in the independent source.
The completed independent executions cover native cases 42 and 124 and GMP
case 124. The native and GMP implementations agree on every recorded counter
for case 124. These remain selected checks, not a second complete traversal.
Record audits do not replace executing the C++ inequality checks.

## Reproduce all 125 primary cases

Requires a C++17 compiler supporting signed `__int128_t`. Do not use
`-DNDEBUG`. The output directory must be empty or new, so the delivered
records are preserved.

```sh
python3 code/run_primary.py --workers 7 --output verification/replayed
python3 code/audit_records.py verification/replayed
```

Choose fewer workers when appropriate. The driver saves one complete log
per case and records compiler information, exact parameters, hashes, return
codes and elapsed time. A failed or unresolved branch never counts as a proof.

For a selected diagnostic:

```sh
mkdir -p build
g++ -O3 -std=c++17 code/verify_contacts.cpp -o build/verify_contacts
build/verify_contacts 42 43 327 200 16922 8192 16922
```

Only all cases from 0 through 124 establish the universal finite alternative.

## Reproduce the independent cross-checks

The independent source uses endpoint scale 2^19, two-dimensional row vertex
enumeration and depth minimization from lower endpoints. Its finite engine is
unchanged from the supplied independent implementation; only its analytic
startup check is updated from coefficient 3/20 to 2/11. The diff and a
source-identity audit are included.

```sh
g++ -O3 -std=c++17 code/verify_independent.cpp -o build/verify_independent
build/verify_independent 42 43 327 200 16922 8192 16922
build/verify_independent 124 125 327 200 16922 8192 16922
```

The optional GMP build requires its development headers and libraries:

```sh
g++ -O3 -std=c++17 -DUSE_GMP code/verify_independent.cpp -lgmpxx -lgmp -o build/verify_independent_gmp
build/verify_independent_gmp 124 125 327 200 16922 8192 16922
```

The delivered independent executions cover the selected cases stated in their
summary. They are not a second complete traversal. The mathematical result is
computer assisted and is not a proof-assistant formalization.
