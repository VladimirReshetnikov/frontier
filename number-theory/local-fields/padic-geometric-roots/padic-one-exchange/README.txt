One exponent exchange: exact p-adic root counts
==============================================
report.tex / report.pdf: theorem, proof, arithmetic corollary, and application
to the ProveIt article's exponent-precision question. The maxima count
distinct roots over the completed algebraic closure, not over Q_p itself.
No GRH assumption or Lean formalization is used.

Run python3 verify.py --full (Python standard library only). The replay
compares the one-exchange formula to independent minimum-weight Pascal
minors using exact Bareiss elimination and Jacobi complementary minors.
For each enumerated support and prime it checks all positive breakpoints,
one representative in each interval, and a fixed grid. It separately
checks 161 closed thresholds and digit budgets. See verification.txt.
