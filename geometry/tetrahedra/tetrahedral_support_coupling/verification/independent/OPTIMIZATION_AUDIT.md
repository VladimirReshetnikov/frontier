# Equivalence of the two independent evaluators

`verify_budget_independent_fast.cpp` differs from the preceding independent
source in its candidate/tuple evaluation order and caching, plus descriptive
comments and the `<utility>` include. Polygon construction, contraction,
parameter validation, pure certificates, candidate families, minimum-value
bins, splitting rules, and affine-depth allocation are unchanged.

For a fixed row-vertex tuple, write

- A_i = F times its integer corner residual;
- B = 27*theta_den times its transported-defect constant;
- b_i = 27*theta_den times its transported-defect depth coefficient.

The older source evaluates the affine objective as

    mu*B + DQ*sum_i(k_i*A_i)
          + sum_i a_i*(-k_i*A_i + mu*b_i).

The optimized source caches exactly A_i, B, and b_i, then evaluates that
same expression and passes the same constant/coefficient pair to the
unchanged lower-endpoint affine minimizer. This is an integer identity;
no rounding or floating-point step is introduced.

The older order loops over every tuple, permanently discarding each
candidate at its first negative affine minimum. The optimized order loops
over candidates, rejecting a candidate at its first negative tuple. Both
accept if and only if there exists one candidate whose objective is
nonnegative for every tuple. Both return the first surviving candidate in
the same fixed candidate order. Thus even the proof-versus-defect label
is preserved.

The lazy cache uses mixed-radix decoding with row 3 varying fastest, exactly
the old nested-loop order. A new tuple is appended only when the requested
index equals the current cache size, so all tuples are generated once in
order and none is omitted. Cached values are independent of the candidate.
No reference into the cache is retained across a potential append.

The signed-width bound is unchanged: moving multiplication by fixed positive
constants into the cache does not increase any intermediate expression beyond
an expression already bounded by `ARITHMETIC_AUDIT.md`.

Consequently the acceptance predicate is unchanged on every cell. The whole
traversal is also unchanged, since its splitting choices depend only on the
cell and acceptance decision. The selected native logs additionally confirm
identical node, proof, empty, depth-split, bin-split, chamber-split, defect,
and maximum-depth counts for cases 42 and 124. `check_records.py` checks
those equalities before recording the arbitrary-precision cross-check.
