Six powers at discriminant -432
============================
report.tex / report.pdf: proof, exact valuation table, and provenance.
replay.js: standalone Node certificate for the normalized determinant,
its isometries, and the family with an exact local zero.
span.cpp: complete finite scan up to span 512, after parity and mod-4
reductions. exceptions.txt records the first-prime failures (u,v,c,d,n).
audit.py checks the count combinatorially and recomputes all fallback
determinants independently over both primes.

Replay (Node.js, C++17 compiler, Python 3):
  node replay.js | cmp results.json -
  g++ -O3 -std=c++17 span.cpp -o span
  ./span 512 > regenerated-span.txt 2> regenerated-exceptions.txt
  cmp span.txt regenerated-span.txt
  cmp exceptions.txt regenerated-exceptions.txt
  python3 audit.py | cmp audit.txt -
  sha256sum -c SHA256SUMS

The full span scan took about 2m31s. All 26,869 first-prime
failures are resolved by the second prime. No Lean verification.
The unrestricted problem at -432 remains open.
