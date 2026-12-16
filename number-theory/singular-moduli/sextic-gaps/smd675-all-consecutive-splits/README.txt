DISCRIMINANT -675: ALL CONSECUTIVE SPLITS
========================================

report.tex / report.pdf  Written proofs and source links.
replay.js                Exact local and full finite-sweep replay.
results.txt              Output of the default replay.
class-polynomial.json    Pinned coefficients, ascending order.
audit.py / audit.txt     Independent phase census, short-shift audit, and
                         two 21-digit local-root determinant checks.
prerequisites/           The earlier span-768, compact-five width-160,
                         and coefficient-field results used in the proof.
SHA256SUMS               Archive integrity checks.

  node replay.js
  node replay.js --quick
  node replay.js --local
  python3 audit.py
  sha256sum -c SHA256SUMS

The default runs the full width-(384,128,64) finite sweeps.
The smaller quick replay exercises the same methods; local mode checks
the affine identity, root bounds, phase census, and sharp witness.
The program uses BigInt for the high-precision lifts and giant intervals.
Build the report with pdflatex report.tex (twice).

No Lean proof is included. The unrestricted rational case remains open.
