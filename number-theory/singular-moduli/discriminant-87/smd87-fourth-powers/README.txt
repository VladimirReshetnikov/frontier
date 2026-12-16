Six powers at discriminant -87
==============================
report.tex / report.pdf: written proof and provenance.
replay.js: stand-alone Node.js certificate for the modulo-12 census.
checks.json: replay summary with --deeper, including independent raw
power-basis checks. certified-mod12.json: all certified multisets; u is
the sorted residue list, mu is the first successful precision (3^mu).
union.py: stand-alone Python 3 code for the mod-8 test at 5 and the
combined mod-24 census. union.txt: expected combined output.

Full replay (no third-party dependencies):
  node replay.js --deeper --list > regenerated.log
  sed -n '1p' regenerated.log > regenerated-checks.json
  sed -n '2p' regenerated.log > regenerated-mod12.json
  cmp checks.json regenerated-checks.json
  cmp certified-mod12.json regenerated-mod12.json
  python3 union.py regenerated-mod12.json
  sha256sum -c SHA256SUMS

To use the mod-12 lookup, reduce each of the six distinct integer
exponents modulo 12 and sort (keep multiplicities). If the list
appears, all lifts are independent. Independently, the exact powered
support and balanced-class results have short proofs modulo 3.
A failed test does not imply dependence.

The combined count comes from the union, not the sum, of the tests
at 3 and 5. The earlier mod-63 certificate is not counted here.
The general rational six-term question remains open. No Lean check.
