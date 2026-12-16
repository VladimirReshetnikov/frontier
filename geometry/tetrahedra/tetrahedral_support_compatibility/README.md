# Support-Contact Compatibility and a Sharper Tetrahedral Enclosure Bound

Research report prepared for Vladimir Reshetnikov, 10 December 2026.

## Result

For every three-dimensional convex body K, the minimum enclosing tetrahedron
has volume at most

    9 (1000/1621)^(1/3) vol(K) = 7.661518204120625... vol(K).

Together with the parallelepiped lower bound, this gives

    4.5 <= v_* <= 7.661518204120625...

The strongest supplied endpoint was 450^(1/3) = 7.663094323935531....
The reduction is modest: 0.00157611981490576..., or approximately 0.0498284%
of the previous interval width above 4.5.

The complete exact run covered all 125 cap arrays, visited 4,377,633 nodes,
and finished with zero unresolved leaves. All eight execution parts exited
successfully. A separate implementation passed cases 0, 42, 84, and 124;
its GMP arbitrary-precision replay of case 124 also passed. The independent
executions are selected cross-checks, not a second complete 125-case run.

The paper also gives an analytic transfer of the old certificate to the
weaker improved endpoint 9(10000/16201)^(1/3), a stronger depth-gap theorem,
a sharp complementary-excursion sum estimate, and a tighter interpolated
mixed-volume defect budget.
An additional proved projected-contact inequality preserves a third contact
in each pair-defect estimate; it is a future certificate ingredient and was
not used to claim a larger numerical endpoint.

## Contents

- `tetrahedral_support_compatibility.pdf`: the complete paper.
- `tetrahedral_support_compatibility.tex`: the complete TeX source.
- `figures/`: the explanatory figure included by the paper.
- `code/verify.cpp`: fixed-parameter entry point for the new exact certificate.
- `code/primary_executed.cpp`: the exact source used for the recorded complete
  run, preserved byte for byte. Its parameters were supplied explicitly.
- `code/primary_core.inc`: identical proof computations, with its main function
  renamed and an explicit successful return value added for the fixed entry point.
- `code/verify_independent.cpp`: a separate implementation, with different row
  vertex enumeration and a different affine-depth minimization formulation.
- `code/audit_records.py`: verifies the complete case coverage, source identity,
  parameter arithmetic, and tree accounting in the recorded runs.
- `code/audit_constants.py`: independent rational constant, candidate-family,
  and signed-integer range audit.
- `code/check_entry_point.py`: checks the limited changes from the recorded
  source to the fixed entry point.
- `code/check_analytic_transfer.py`: checks all new rational hypotheses of the
  analytic transfer theorem.
- `code/make_figures.py`: explanatory plot generation; never a proof test.
- `verification/`: execution logs, exact summaries, geometry/source audits,
  and independent-check records.
- `prior_certificate/`: the supplied old 81/50 verifier and its original
  complete records, retained for the analytic transfer theorem. These are
  source records from the attachment, not newly executed old runs.

## Build the paper

The delivered PDF was compiled with Tectonic:

```sh
tectonic -X compile --keep-logs tetrahedral_support_compatibility.tex
```

A normal LaTeX installation with the listed standard packages may instead use:

```sh
latexmk -pdf tetrahedral_support_compatibility.tex
```

The figure PDF is already included. Recreating it is optional and requires
Python, NumPy, and Matplotlib:

```sh
python3 code/make_figures.py
```

## Reproduce the exact proof

Build with a C++17 compiler supporting signed 128-bit integers. Keep assertions
enabled; do not use `-DNDEBUG`.

```sh
g++ -O3 -std=c++17 code/verify.cpp -o verify
python3 code/check_entry_point.py
python3 code/run_verification.py --jobs 8
```

The driver executes the eight disjoint ranges used in the supplied new run:
`[0,16)`, `[16,32)`, `[32,48)`, `[48,64)`, `[64,80)`, `[80,96)`,
`[96,112)`, and `[112,125)`. It saves new logs under `verification/replayed/`
and refuses to overwrite existing replay logs. Select a fresh `--output`
directory for another replay. Fewer jobs are valid and use fewer CPU cores.
The full computation is substantially more expensive than the short audits.

Alternatively, any individual half-open case range can be checked directly:

```sh
./verify 42 43
./verify 0 125
```

A partial range is not a complete universal proof. The finite theorem requires
all cases 0 through 124. The last-successful-candidate cache is checked anew
on every node; a different choice of range boundaries may change some traversal
statistics without changing the acceptance condition.

Check the delivered records without repeating the long traversal:

```sh
python3 code/audit_records.py --output verification/rechecked_summary.json
python3 code/audit_constants.py
python3 code/audit_independent_records.py
python3 code/check_analytic_transfer.py --output verification/rechecked_transfer.json
```

These short scripts check records and exact arithmetic. They do not substitute
for execution of the C++ verifier or for the geometric proofs in the paper.

## Independent implementation

```sh
g++ -O3 -std=c++17 code/verify_independent.cpp -o verify_independent
./verify_independent 42 43
```

For the arbitrary-precision version, install GMP development libraries:

```sh
g++ -O3 -std=c++17 -DUSE_GMP code/verify_independent.cpp -lgmpxx -lgmp -o verify_independent_gmp
./verify_independent_gmp 124 125
```

The delivered independent records explicitly state the cases actually run.
They are selected cross-checks, not a second complete 125-case execution.
The primary verifier supplies the complete coverage. The independent verifier
can be run on `[0,125)` if a full second implementation replay is desired.

## Proof scope

The geometric reductions are proved in the paper. The finite layer covers
continuous depth and row domains by exact outer polygons, depth boxes, and
closed subdivisions. Each accepted nonempty node uses one fixed certificate
valid at every row-vertex tuple and throughout its depth-sum slice. No floating
point value authorizes acceptance.

This is a computer-assisted mathematical proof, not a proof-assistant
formalization or a claim that the exact universal extremal constant is known.
Larger thresholds investigated during research are not included as proved
universal endpoints.
