Pair-quartet gap theorem and a quadratic-field minimum at -87
============================================================
report.pdf and report.tex give the two statements and proofs.
Run node replay.js for the exact width-64 certificate and audits,
or node replay.js --audit-only for the short independent checks.
checks.txt is the expected output. No npm dependencies.
count.cpp independently counts candidate supports with C++17.
baseline.js and baseline-checks.txt reproduce the weaker width-48
certificate. The bundled prior proofs supply the CM ordering details
and the full-span-320 certificate. Neither theorem uses RH or GRH.
These are written proofs with executable certificates, not Lean.
