Exact sparse-root dilation at every closed cyclotomic boundary
==============================================================
report.tex / report.pdf: unconditional proof of the dilation identity
for all primes, levels and term counts, the high-count divisibility
refinement, and explicit maxima below p^4 terms at odd primes.
The results count geometric roots and are not Lean-formalized.

Run python3 verify.py (standard library only). It checks the complete
high-weight range for ten odd primes up to 31, terminal witnesses,
denominator bounds and weighted Pascal examples. See replay-results.txt.

The last two sections prove rigidity through p^2 terms, characterize the
maximizing supports, give mixed examples with p^2 + 1 terms and include
the binary table below eight terms.
Run python3 check_rigidity.py for finite tests of the converse and a
repeated-root example. The auxiliary python3 verify-prime-cube.py checks
the small-budget table and power map. See prime-cube-results.txt.
