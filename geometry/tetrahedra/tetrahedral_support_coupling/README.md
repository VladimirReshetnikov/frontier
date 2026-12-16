# Support Optimality and Contact Subdivision for Tetrahedral Enclosures

Research report prepared for Vladimir Reshetnikov, 10 December 2026.

## Main result

For the least universal enclosing-tetrahedron volume ratio `v_*`, the paper proves

```text
9/2 <= v_* <= (48600000/108667)^(1/3)
             = 7.64738339838899726972356561990670403084...
```

The stronger supplied report gave `v_* <= 450^(1/3) = 7.6630943239355315...`.
The upper endpoint decreases by approximately `0.0157109255465338`, reducing
the previous interval width by approximately `0.49669482%`. The lower endpoint
remains `9/2`; the exact extremal constant is not determined by this work.

The main finite target is `theta_0=163/100`, with retained depth
`D_0=16929/8192`. A rational analytic transfer gives the final target
`theta=326001/200000`. The paper also proves stronger support-optimality and
transported-defect lemmas, and a separate analytic improvement using the
inherited finite certificate alone.

## Contents

- `tetrahedral_support_coupling.pdf` — complete paper.
- `tetrahedral_support_coupling.tex` — complete LaTeX source.
- `figures/` — the exact-domain illustrative figure, in PDF and PNG.
- `code/verify_contacts.cpp` — the frozen primary exact verifier.
- `code/run_primary.py` — builds the verifier and reruns all 125 cases.
- `code/check_records.py` — checks completeness, accounting and provenance of the primary records.
- `code/verify_constants.py` — exact rational constants, cap cover, rounding, final transfer and displayed numerical bounds.
- Other Python files in `code/` — support-gap and transfer calculations, plus figure generation.
- `verification/primary/` — all nine complete primary logs, run manifest, compiler version and aggregate summary.
- `verification/independent/` — independent C++ implementations, selected native and GMP logs, arithmetic and optimization audits, and the independent record checker.
- `verification/audits/` — primary arithmetic and algorithm-equivalence audits and selected earlier comparison records.
- `inherited/retained_depth/` — the supplied retained-depth certificate sources and records supporting the separate inherited-certificate transfer.
- `PROOF_AUDIT.md` — proof obligations, implementation alignment and the scope of every completed check.
- `SOURCES.md` — attached inputs and literature.
- `SHA256SUMS.txt` — package file hashes.

The original input archives are unchanged. They are identified by hash in
`verification/input_provenance.json`.

## Completed verification

The primary computation covers **all 125 cases** and records:

| Quantity | Count |
|---|---:|
| Visited nodes | 8,778,238 |
| Accepted proof leaves | 5,775,395 |
| Empty leaves detected in depth contraction | 3,388 |
| Binary depth subdivisions | 1,382,002 |
| Three-way minimum-index subdivisions | 455,703 |
| Four-way minimum-value subdivisions | 1,161,750 |
| Leaves involving a defect certificate | 2,804,554 |
| Maximum recursion depth | 30 |
| Unresolved cases or leaves | 0 |

The independent implementation checks **cases 42 and 124** at a different
endpoint scale. GMP polynomial arithmetic independently replays **case 124**.
All recorded native and GMP counters agree there. These are selected-case
cross-checks, not a second complete 125-case verification.

All proof acceptance decisions use integers or exact rational arithmetic.
The main signed-128 expressions are bounded by `2^125`, safely inside their
representable range. Floating-point operations format logs, figures and
displayed decimals only. This is a computer-assisted mathematical proof;
it is not a proof-assistant formalization.

## Fast checks of the supplied artifacts

From the package directory, with Python 3:

```bash
python3 code/verify_constants.py
python3 code/check_records.py
python3 verification/independent/check_records.py
python3 code/check_contact_variance_gap.py
python3 code/optimize_inherited_transfer.py
python3 code/check_transfer_1630005.py
python3 inherited/retained_depth/code/check_constants_and_records.py
```

These commands check exact constants and the supplied completed records. They
do not themselves rerun the full C++ domain traversal. The inherited record
checker validates the supplied earlier records; no new full replay of that
earlier forest is claimed.

## Rerun the full primary verification

Requires GCC or Clang with C++17 and signed `__int128` support. No external C++
library is needed for the primary verifier. Assertions must remain enabled.

```bash
python3 code/run_primary.py --workers 9
```

Use fewer workers when appropriate for the available processor. The supplied
run completed in about 632 seconds with nine ranges in parallel; runtime
varies with hardware and load. The script writes fresh logs to
`verification/rerun/` and checks their complete coverage. Their node counts
must match the supplied results. Timing text and corresponding log hashes
can differ on a new execution.

To run an individual case directly after compilation:

```bash
g++ -O3 -std=c++17 code/verify_contacts.cpp -o verify_contacts
./verify_contacts 124 125 163 100 16929 8192 16929
```

The first two numbers specify a half-open case range. The remaining numbers
are the theorem parameters and must be supplied exactly. The native arithmetic
audit is for this parameter set; arbitrary exploratory arguments are not
certified by it. An unresolved cell or node limit returns failure, never a
successful proof.

For the independent native and GMP builds, follow
`verification/independent/README.md`. GMP requires its development headers
and libraries. The optimized independent source is
`verify_budget_independent_fast.cpp`.

## Rebuild the PDF

The included figure is already generated. With Tectonic:

```bash
tectonic tetrahedral_support_coupling.tex
```

Alternatively, run `pdflatex` twice with a standard TeX installation providing
the packages named in the preamble. To regenerate the illustration, install
Matplotlib and run `python3 code/make_contact_figure.py`. The illustration is
not used in any proof decision.
