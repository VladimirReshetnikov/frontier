Six powers at discriminants -1323 and -432
==========================================
report.tex / report.pdf: uniform 3-adic classification, valuation law,
and the bound for -1323 through exponent span 768.
prior-parity-proof.pdf: proof of the separate 2-adic input at -432.

Replay:
  node replay.js | cmp results.jsonl -
  g++ -O3 -std=c++17 span.cpp -o span
  ./span 768 > regenerated-span.txt 2> regenerated-exceptions.txt
  cmp span.txt regenerated-span.txt
  cmp exceptions.txt regenerated-exceptions.txt
  python3 audit.py | cmp audit.txt -
  sha256sum -c SHA256SUMS

The span replay projects each minority column to a two-dimensional
quotient modulo 1000003 and tests all projective collisions. It runs in
about 54 seconds in the verification environment. The audit checks
all 90,178 first-prime failures by independent determinant calculations
at both primes. Output columns of span.txt are span, majority supports,
minority projections, zero projections, and number of fallbacks.

No Lean verification. Both unrestricted questions remain open.
