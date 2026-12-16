# Independent review of the new manuscript's finite section

Reviewed the finite section of `tetrahedral_asymmetric_contacts.tex`, including
the exact domain, cap cover, polynomial Phi, and integer arithmetic boundary.
The displayed mathematical content matches the unchanged primary source at
parameters 409 250 16922 8192 16922. No mathematical correction was found.

## Exact correspondence of the candidate polynomial

Write F=10^6, Q=2^20, S=6Q. Stored row entries are S times Y_ij and stored
depth endpoints are Q times a_i. Since GN=DN, the source's corner threshold
is uniformly Rhat0. Its cached corner residual is therefore

```
data.d[m] = 27 S^3 (T_m - tau0).
```

At the upper depth endpoint a_i=hi_i/Q, its cached defect expression is

```
data.db = F Q S^3 (Z_E - C0).
```

Consequently the initial source value

```
mu*27*data.db + sum_m (DQ-hi_m)*F*k_m*data.d[m]
```

is exactly 27 F Q S^3 times the displayed polynomial

```
Phi(a,Y)=sum_m k_m(D0-a_m)(T_m-tau0)+mu(Z_E-C0).
```

The same mu occurs in the code and the manuscript; no factor of 27 is
missing. Decreasing depth i by t_i/Q changes this scaled value by

```
t_i*(F*k_i*data.d[i] - mu*27*F*data.sums[i]*S^2),
```

exactly the coefficient used in the greedy minimization. Thus the source
proves the displayed polynomial on the entire depth box intersected with
the exact sum plane, after safe enlargement by dropping sortedness in that
minimization.

The implemented edge set E is the set of reciprocal minimum-coordinate
pairs in the current row chamber. Since each row selects only one minimum
index, E is a matching and contains at most two edges. This property is
used both by the pure-row-defect test and by the native arithmetic bound.

## Editorial clarifications recommended to the author

1. Describe the endpoints of the depth boxes, rather than the real depth
   variables, as belonging to Q^{-1} Z.
2. State explicitly that the implemented raw edge subset is the reciprocal
   minimum-coordinate matching.
3. Qualify the signed-128 statement as applying to the finite C++ verifier.
   The new Python rational checkers correctly use arbitrary precision.

At the first review, the execution paragraph was explicitly marked as a
draft while the new traversal ran. The traversal has subsequently completed:
all 125 roots and the complete-record audit passed, with 20,431,471 nodes,
maximum depth 39, and zero unresolved roots. The execution gate for replacing
the draft paragraph is therefore satisfied. A separate UBSan replay of
case 109 passed with 52,815 nodes and identical non-timing counters to the
optimized case. The final execution details are recorded in
`FINITE_DOMAIN_AUDIT_1636.md` and `verification/fresh_theta1636/summary.json`.

## Additional mathematical review

The new convex-dual separation, distinguished-contact caps, and
forced-positive-deficit amplification were also reviewed. In particular,
the L-dependent contact-weight correction is

```
w_star(L_star)-w_star(L)=(L_star-L)*(0,2/3,1/3),
```

which justifies the stated tangent error term. The dual upper bound
increases with L because mu<ell0 and decreases with the diagonal; the
inequality log(T)>=1-1/T then makes the exact rational separation valid.
The upper contact cap is monotone on the used depth interval. The eight
directed triangular cycles each contain every directed gap twice in total,
giving precisely the fourth-root amplification claimed in the paper.
No mathematical issue was found in these steps. This additional review
does not replace the independent rational and Bernstein checkers.

This is a manual source and mathematical review, not an independent second
full implementation or a proof-assistant formalization.
