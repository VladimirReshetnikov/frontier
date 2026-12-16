Two-sided outlier bounds for six powers at discriminant -87
==========================================================
report.pdf: proof, both weighted gap cutoffs, and evidence.
report.tex: LaTeX source.
Run node replay.js for the lower-outlier theorem (highest-five span 160).
Run node replay.js --upper for the upper theorem (lowest-five span 128).
Scripts are standalone, with no npm dependencies. Use --audit-only
for short direct modular determinant comparisons instead of the scans.
Both scans emit the exact first-prime exceptions and second-prime checks.
count.cpp independently counts the finite supports using C++17.
baseline.js and baseline-checks.txt contain the original lower-span-128
certificate using a weaker cutoff. prior-span-320/ includes the
earlier full-span proof and exact replay used as the common base.
The unrestricted six-term question remains open. No Lean formalization.
