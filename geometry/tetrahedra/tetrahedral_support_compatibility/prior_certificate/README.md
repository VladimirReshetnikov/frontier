# Supplied old certificate

These files are copied from the attached retained-depth report. They support
the old finite contact alternative at theta = 81/50, total depth 16939/8192,
and volume ceiling 3524/1000.

They are used only for the paper's analytic transfer theorem. The stronger
new main result has a new complete 125-case computation in `verification/`.

The source and log hashes match the supplied summary. The original records
cover all cases 0 through 124 in three disjoint parts. The original full run
was not repeated during this task; `code/audit_prior_record.py` checks the
identity and exhaustive recorded coverage of these supplied files.

To replay the old certificate independently:

```sh
g++ -O3 -std=c++17 prior_certificate/verify_162.cpp -o verify_old
./verify_old 0 125
```

Keep assertions enabled. The older proof uses endpoint scale 2^22, whereas
the new primary and independent sources use endpoint scale 2^20.
