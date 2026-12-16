Six powers at discriminant -675
===============================
report.tex and report.pdf: proof of the three-class restriction,
unique completion (including the second-digit branch), independence
through exponent span 768, and the two-sided local-zero example.
replay.js: independent Node certificate with exact arithmetic.
span.cpp: two-prime projection and collision sweep.
audit.py: independent deterministic fallback audit and counts.

To replay:
  node replay.js | cmp results.json -
  g++ -O3 -std=c++17 span.cpp -o span
  ./span 768 > regenerated-span.txt 2> regenerated-exceptions.txt
  cmp span.txt regenerated-span.txt
  cmp exceptions.txt regenerated-exceptions.txt
  python3 audit.py | cmp audit.txt -
  sha256sum -c SHA256SUMS

span.txt columns: span, majority shapes, projections, zero
projections, first-prime failures. Each exceptions.txt row is u v d n m
in the notation of the report. All 90,437 first-prime failures pass
at the second prime. No Lean verification; the unrestricted six-term
question at discriminant -675 remains open.
