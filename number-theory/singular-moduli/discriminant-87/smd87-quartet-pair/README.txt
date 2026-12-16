The fourth-gap theorem for six powers at discriminant -87
========================================================
report.pdf and report.tex give the theorem, the analytic cutoff,
and the proof of the 2-adic reduction. The CM cycle proof is
bundled under prior-CM-cycle/.

Run node replay.js for the strengthened width-20 verification.
Expected output: checks.txt. No npm packages are required.
Use --audit-only for independent modular determinant tests and
a planted multi-root test. The full verification uses BigInt
arithmetic; it does not iterate over the finite range of shifts.
baseline.js and baseline-checks.txt preserve the width-16 run with
the original cutoff. The report derives the lower analytic cutoff.
The rational six-term problem is still open. This is not Lean.
