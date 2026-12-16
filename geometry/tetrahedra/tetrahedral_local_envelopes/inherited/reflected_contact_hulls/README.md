# Reflected Contact Hulls and Stronger Tetrahedral Enclosure Bounds

Research report prepared for Vladimir Reshetnikov, 10 December 2026.

## Result

Let m(K) be the minimum volume of a tetrahedron containing a
three-dimensional convex body K, and let v_* = sup_K m(K)/volume(K).
The paper establishes

~~~text
9/2 <= v_* <= (12150000/27251)^(1/3)
             = 7.6394943036170127264520357613...
~~~

The strongest attached report gives 7.6473833983889972697....
The upper endpoint decreases by 0.00788909477198454327..., removing
approximately 0.2506556645% of the previous interval width above 4.5.
The exact extremal constant is not determined.

The proof combines the compatibility report's stronger support slack,
the shifted-product depth argument, and the coupling report's exact
contact-domain verifier. A fresh exhaustive run establishes the finite
target 327/200. A new rational weighted-AM–GM diagonal certificate and
a transfer using a reflected contact hull then give the final target
81753/50000.

## Contents

- **tetrahedral_reflected_contact_hulls.pdf**: complete paper.
- **tetrahedral_reflected_contact_hulls.tex**: complete manuscript source.
- **figures/**: explanatory scientific figure and its source.
- **code/verify_contacts.cpp**: frozen primary exact verifier.
- **code/run_primary.py**: compiler and full 125-case execution driver.
- **code/verify_independent.cpp**: separately implemented verifier.
- **code/audit_constants.py**: exact finite parameters, cap cover, rounding,
  diagonal authorization, and native integer range bounds.
- **code/audit_records.py**: complete primary record, source identity, and
  tree-accounting audit.
- **code/audit_independent.py**: selected native/GMP record and source-edit audit.
- **code/check_amgm_diagonal.py**: exact rational proof of the new diagonal cap.
- **code/check_reflected_hull_transfer.py**: exact final transfer inequalities.
- **verification/**: completed records, parameter checks, mathematical and
  source audits, and input provenance.
- **SHA256SUMS.txt**: hashes of all delivered package files.

## Fast audits

Run with Python 3 and assertions enabled:

~~~sh
python3 code/audit_constants.py
python3 code/audit_records.py
python3 code/audit_independent.py
python3 code/check_amgm_diagonal.py
python3 code/check_reflected_hull_transfer.py
~~~

Every proof comparison in these scalar checks uses integers or fractions.
The record audits verify the supplied completed logs; they do not rerun
the C++ traversal or replace the geometric proofs.

## Replay the full finite certificate

The primary source is byte-identical to the one in the supplied
support-coupling report. The new theorem uses the following explicit
parameter tuple:

~~~text
theta numerator/denominator: 327 / 200
retained-depth numerator/denominator: 16922 / 8192
authorized original-depth numerator: 16922
endpoint scale: 2^20
~~~

Requires a C++17 compiler with signed __int128_t support. Keep
assertions enabled; do not use -DNDEBUG.

~~~sh
python3 code/run_primary.py --workers 7 --output verification/replayed
python3 code/audit_records.py verification/replayed
~~~

The output directory must be new or empty. Fewer workers are valid.
All 125 cases are required. Each case covers a continuous domain of
depth intervals and contact polygons, not one sample body.
An unresolved cell, resource cap, or failed assertion is a failure.

A selected diagnostic can be run as follows:

~~~sh
mkdir -p build
g++ -O3 -std=c++17 code/verify_contacts.cpp -o build/verify_contacts
build/verify_contacts 42 43 327 200 16922 8192 16922
~~~

The defaults inside the inherited exploratory source are not the
parameters of this theorem. Use the explicit tuple above or the driver.
The native arithmetic audit is for those fixed parameters.

## Replay the selected independent checks

The independent implementation uses endpoint scale 2^19, a different
row-vertex construction, and affine-depth minimization from lower
endpoints. Its corner threshold is theta0; the primary run proves the
slightly larger rounded threshold tau0. Both suffice for the stated
transfer, and their traversal counts are not expected to agree. Only its analytic startup authorization was changed from
the earlier 3/20 diagonal slack to the proved 2/11 slack. The exact
source diff and identity check are included.

~~~sh
mkdir -p build
g++ -O3 -std=c++17 code/verify_independent.cpp -o build/verify_independent
build/verify_independent 42 43 327 200 16922 8192 16922
build/verify_independent 124 125 327 200 16922 8192 16922
~~~

The arbitrary-precision version requires GMP development headers and libraries:

~~~sh
g++ -O3 -std=c++17 -DUSE_GMP code/verify_independent.cpp -lgmpxx -lgmp -o build/verify_independent_gmp
build/verify_independent_gmp 124 125 327 200 16922 8192 16922
~~~

The delivered records contain successful native runs of cases 42 and 124
and a successful GMP run of case 124. Every recorded counter for case 124
agrees between native and GMP arithmetic. These are selected implementation
cross-checks. The complete primary run supplies the full 125-case coverage.

## Rebuild the document

The figure PDF is included. With Tectonic:

~~~sh
tectonic -X compile --keep-logs tetrahedral_reflected_contact_hulls.tex
~~~

A standard LaTeX installation with the common packages named in the
preamble can instead run pdflatex twice. Figure regeneration is optional
and uses Python, NumPy, and Matplotlib. Plot values never authorize
proof acceptance.

## Scope

The result is a computer-assisted mathematical proof with exact finite
inequalities and separately reviewed geometric reductions. It is not a
proof-assistant formalization. The comparison is explicitly with the
three supplied reports; the paper makes no exhaustive worldwide
priority claim.
