The five-term theorem in relative degree four, through class number 100
======================================================================
report.tex and report.pdf: theorem, proof, and pinned references.
smd-relative-quartic-pure-dyadic-complete-replay.js: exact replay driver.
The accompanying scripts and JSON files are local inputs to the driver.
replay-16.jsonl, replay-32.jsonl and replay-64.jsonl: complete run outputs.
boundary-replay.json: focused rerun binding the exact joint norm coefficients.
audit.py / audit.txt: independent coverage and boundary arithmetic audit.
prerequisites/: the preceding 53,862-order paper, proofs and full replays.

Run from the extracted directory:
  for h in 16 32 64; do
    node smd-relative-quartic-pure-dyadic-complete-replay.js "$h" \
      | diff -u "replay-$h.jsonl" -
  done
  python3 audit.py
  sha256sum -c SHA256SUMS

Append --local-only to use the stored baseline instead of rebuilding the
census, composition tables and magnitude comparisons. Node.js and Python 3
require no extra packages. Build TeX with two pdflatex passes. The code and
certificates are exact arithmetic, not a Lean formalization.
