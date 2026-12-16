Exact sparse root counts over the prescribed field Q_p
29 November 2026

- report.pdf and report.tex: theorem, written proof and split witness.
- replay.py: exact Python 3 (standard library only). Run python replay.py.
- checks.txt: replay output.
- witness-p3-t9.json: nine-term integer polynomial. Coefficients are
  in ascending exponent order; listed seeds and roots use Z=X-1.

The checks verify 1,601,648 scalar budgets over fifteen primes, 727
general quadratic congruence checks, 64 exceptional exact identities,
and an explicit Hensel certificate for the ten distinct Q_3 roots.
This is not Lean-formalized. Verify files with sha256sum -c SHA256SUMS.
