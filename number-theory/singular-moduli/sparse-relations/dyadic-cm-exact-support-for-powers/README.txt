Exact sparse supports for powers at dyadic CM conductors
======================================================
report.tex / report.pdf: proof, source links, and scope of the results.
replay.js / replay-results.txt: exact finite scan and density enclosures.
audit.py / audit-results.txt: independent rational and CRT arithmetic.
SHA256SUMS: integrity manifest.

Run:
  node replay.js > rebuilt.txt
  diff -u replay-results.txt rebuilt.txt
  python3 audit.py
  pdflatex report.tex
  pdflatex report.tex
  sha256sum -c SHA256SUMS

No external dependencies for the Node and Python calculations. The two
scans use different boundaries between residue tables and local lifting.
The mathematical justification of all level cutoffs is in the report.
The least multipliers and the miss density concern the stated sufficient
tests, not any proven failure of sparse independence. No Lean claim.
