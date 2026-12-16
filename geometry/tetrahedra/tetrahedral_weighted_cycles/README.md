# Paired Excursions and Weighted Contact Cycles

**A Sharper Tetrahedral Enclosure Bound**  
Research paper prepared for Vladimir Reshetnikov, 10 December 2026.

## Result

Let `m(K)` be the minimum volume of a tetrahedron containing a convex body
`K` in three-dimensional Euclidean space. For
`v_* = sup_K m(K)/volume(K)`, the paper proves

\[
\frac92\le v_*\le 9\sqrt[3]{\frac23}
=\sqrt[3]{486}=7.8622241826266898214\ldots.
\]

The strongest supplied report gave `27000/3281 = 8.229198415117342...`.
The new bound reduces the interval width by about **9.840566%**.
The lower endpoint is unchanged. The exact optimal value remains unresolved.

## Contents

- `tetrahedral_weighted_cycles.pdf`: the complete paper.
- `tetrahedral_weighted_cycles.tex`: one self-contained LaTeX source file;
  no external figure or bibliography file is needed.
- `code/verify_weighted_cycles.py`: the principal exact verifier, including
  all row patterns, the symmetry reduction, depth triangulation, polynomial
  coefficients, and subdivisions. It needs no external certificate file.
- `code/verify_weighted_cycles_independent.py`: independent reconstruction
  of all 69,090 coefficients by exact finite differences. It shares the
  principal verifier's audited enumeration and subdivision routines.
- `code/verify_constants.py`: exact comparisons and certified decimal brackets.
- `code/verify_symmetric_obstruction.py`: the two finite-grid obstructions.
- `code/verify_perturbed_latin_obstruction.py`: the stronger limitation for
  the combined finite corner and complementary-pair family.
- `code/verify_all.py`: a convenience runner for all five checks.
- `verification/`: recorded outputs from the supplied scripts.
- `PROOF_AUDIT.md`: a detailed audit of the principal proof and its software.
- `SOURCES.md`: provenance, literature, and SHA-256 digests of the input reports.
- `SHA256SUMS.txt`: digests of the final deliverable files, excluding itself.

## Reproduce the exact checks

Use Python 3.10 or later, with its standard library only:

```sh
python3 code/verify_weighted_cycles.py
python3 code/verify_weighted_cycles_independent.py
python3 code/verify_all.py
```

The first two commands are sufficient to reproduce the finite part of the
main theorem and its independent coefficient check. The third also runs the
auxiliary comparisons and obstruction enumerations. All five programs passed
under Python 3.12.16. The principal check took less than one second in the
preparation environment; runtime depends on the machine.

The principal output must report 1,296 row patterns, 60 complete symmetry
orbits, 28 depth tetrahedra, 1,680 initial cells, 1,974 visited nodes,
147 edge bisections, 1,827 nonnegative-Bernstein leaves, and maximum depth 8.
It raises an error if any required cell remains unresolved. All proof decisions
use exact integers or rational numbers, with no floating-point acceptance rule.

## Compile the paper

With an ordinary TeX Live or MiKTeX installation containing the listed
standard LaTeX packages:

```sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_weighted_cycles.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_weighted_cycles.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_weighted_cycles.tex
```

The third run settles the table of contents if its pagination changes on
the second run. The archive already contains the compiled PDF.

## Proof scope

The paper proves the continuous geometric reductions in detail. Its remaining
quartic inequality is established by a deterministic exact computation with a
small, fully reconstructed Bernstein certificate. This is a computer-assisted
mathematical proof, not a Lean or Rocq formalization. The independent checker
uses a different coefficient algorithm, but it does not independently
formalize convex geometry or the Python runtime.

The finite-grid examples limit particular competitor families on a relaxed
contact domain. Their hulls are not in minimum-enclosure position. They are
not counterexamples to the conjectured universal constant `9/2`.

The claimed advance is an improvement over the three supplied reports.
The targeted literature check does not establish a worldwide priority claim.
