Six powers at discriminant -87: three-prime residue census
=========================================================
report.tex and report.pdf contain the proof, statement, and source links.
input-mod63.pdf and input-mod24.pdf give the two input certificates.
replay.js is standalone Node.js. It reconstructs both inputs and counts
the joint failures, using CRT, Fourier projection, and Burnside.
lookup.js takes six distinct signed integer exponents and tests one
support at a chosen raw 2-adic precision, without running the census.
It is a sufficient test, not a decision procedure for dependence.

To replay:
  node replay.js --powers > regenerated.log
  sed -n '1p' regenerated.log | cmp census.json -
  sed -n '2p' regenerated.log | cmp subgroup.json -
  python3 audit-counts.py
  node lookup.js --bits=7 0 103 538 604 614 829
  node lookup.js --bits=8 0 103 538 604 614 829
  sha256sum -c SHA256SUMS

The first lookup is inconclusive; the second certifies every distinct
lift modulo 1008. --bits selects the raw determinant modulus exponent
and accepts 7 through 30. Default is 8. The full replay takes roughly
12 seconds in the verification environment. --audit-only runs the
smaller controls. subgroup.json is only for the base union before the
additional raw determinant test.

The general six-term problem remains open. No Lean formalization.
