Sparse support at class number six
==================================
report.tex and report.pdf give the three exact results, the 95/101
census, the all-prime disk-depth limits for the remaining six orders,
and the quantitative determinant bound at discriminant -87.

Replay (no third-party dependencies):
  node census.js --polynomials > regenerated.log
  sed -n '1p' regenerated.log | cmp census.json -
  sed -n '2p' regenerated.log | cmp polynomials.json -
  node tails.js | cmp tails.jsonl -
  python3 audit.py | cmp audit.txt -
  sha256sum -c SHA256SUMS

census.js reconstructs class polynomials by outward-rounded complex
intervals, enumerates the small class numbers using Watkins's
completeness bound, and computes the powered cases exactly.
tails.js checks the 2-adic logarithm basis and computes exact dyadic
convolutions for the determinant bound. Output decimal strings
from tails.js are truncated down; use the numerator/denominator for
inequalities. audit.py independently enumerates the orders, checks
the shifted and powered polynomials with integer arithmetic,
computes maximal disk depths, and verifies the analytic rate constant.
orders.csv lists all 101 orders and their certificate categories.

No Lean verification. The unrestricted six-term problem at -87 and
the five other orders outside this census are not resolved here.
