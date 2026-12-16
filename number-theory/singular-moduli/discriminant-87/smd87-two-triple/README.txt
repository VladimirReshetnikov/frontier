Two compact triples at discriminant -87
======================================
report.pdf is the proof; report.tex is the LaTeX source.
Run node replay.js to replay the exact width-80 certificate and audits.
node replay.js --audit-only checks the exact disk and coefficient
bounds and runs the smaller independent exhaustive comparisons.
No npm packages are used. checks.txt is the expected output.
count.cpp independently counts candidate supports from the weighted inequality.
baseline.js and baseline-checks.txt reproduce the weaker width-64 result.
prior-span-320/ contains the common full-span certificate and its proof.
There is no RH/GRH assumption and no Lean formalization.
