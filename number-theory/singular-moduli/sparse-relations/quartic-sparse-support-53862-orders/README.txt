FIVE TERMS IN RELATIVE DEGREE FOUR FOR 53,862 CM ORDERS

report.tex / report.pdf   Written proof and scope of the combined theorem.
extended.js               Exact relative-quartic replay for 20 class numbers.
octic.js / octic.jsonl     Exact certificate for all 208 octic orders.
primary.jsonl / audit.jsonl  Complete q-series and q-product logs.
census.csv / verify.py    Per-class census and independent reconciliation.
prerequisites/            The earlier 11,841-order proof and its replays.
SHA256SUMS                File integrity.

  node extended.js | diff -u primary.jsonl -
  node extended.js --audit | diff -u audit.jsonl -
  node octic.js | diff -u octic.jsonl -
  python3 verify.py
  sha256sum -c SHA256SUMS

Node.js 24 and Python 3 need no external packages. A shorter replay is
node extended.js --class-number 12. The TeX builds with two pdflatex passes.

For the 84 orders at class number four, the only possible relative degree
four already has the full rational root set, so use the pinned ProveIt
article's degrees-at-most-five result. This archive does not claim full
coverage for class numbers 16, 32, or 64, or any new rational sextic result.
No GRH assumption or Lean formalization is used.
