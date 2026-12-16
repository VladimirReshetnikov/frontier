# Tilted Variance and a Stronger Tetrahedral Enclosure Bound

The main result is

\[
  9/2 \le v_* \le (182250/409)^{1/3}
       = 7.638030876468966129755506\ldots .
\]

The strongest supplied endpoint was
(12150000/27251)^(1/3) = 7.639494303617012726...
The improvement is 0.001463427148046596....

## Contents

- **tetrahedral_tilted_variance.tex** and the compiled PDF: complete paper.
- **code/check_analytic.py**: all 53 new rational comparisons.
- **code/check_weighted_tilt_diagonal.py**: a separate diagonal checker.
- **code/audit_inherited_records.py**: independent audit of the full inherited
  primary manifests, log hashes, case coverage, and tree accounting.
- **code/check_delivery.py**: input-archive hashes, cap-cover roundings, and a
  rigorous decimal enclosure of the new endpoint.
- **code/make_figure.py**: illustrative figure; not used for proof acceptance.
- **verification/**: exact outputs, mathematical and arithmetic audit notes,
  and fresh selected replay records.
- **inherited/**: convenience copy of the base verification code and records.
- **inputs/**: all three original supplied ZIPs, preserved byte for byte.
  Their original uploaded names and SHA-256 digests are in
  **verification/input_manifest.json**.

## Short verification

Run from this directory:

~~~sh
python3 code/check_analytic.py
python3 code/check_weighted_tilt_diagonal.py
python3 code/audit_inherited_records.py inherited
python3 code/check_delivery.py
~~~

These checkers use only Python's standard library.
They do not repeat the full finite search.

## Selected or full finite replay

~~~sh
g++ -O3 -std=c++17 inherited/code/verify_contacts.cpp -o verify_contacts
./verify_contacts 124 125 327 200 16922 8192 16922
~~~

The half-open range [124,125) is the fresh selected primary replay.
Using [0,125) requests the complete primary traversal.
Keep assertions enabled; do not compile with -DNDEBUG.
The independent native source and its recorded invocation are also included.
The complete inherited primary forest has 17,679,990 nodes.

The standalone independent replay was run at root 124; its record is
**verification/replay_independent_case124.log**. Its different node count is
expected because it uses a different subdivision algorithm.

## Build the paper

The delivered PDF was compiled with Tectonic. A complete TeX Live installation
can instead use the following two-pass build.

~~~sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_tilted_variance.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_tilted_variance.tex
~~~

The figure PDF is already provided. Regenerating it requires NumPy and
Matplotlib:

~~~sh
python3 code/make_figure.py
~~~

## Proof scope

The new target is theta = 409/250; the inherited finite theorem remains at
theta0 = 327/200. The proof transfers a counterexample at the new target
into the existing finite domain. It does not assert a new exhaustive run at
409/250.

All new acceptance comparisons are rational. The full inherited finite
records were audited; selected primary and independent native replays were
executed freshly. The paper provides the precise mathematical and
computational dependencies.
