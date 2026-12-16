# Proposed GRH ledger rows

Source pin: `161683ec208cf08df64e35d3e159e0d74dd7407f`.

These are proposed entries in the repository's two-column format. The named new modules do not yet exist as checked modules. No repository edit is part of this deliverable.

| Module | Content |
| --- | --- |
| `GRH/Completion/EffectiveTwistCertificate` (proposed) | **Blueprint; not implemented.** Define the actual rational table test on a fixed auxiliary net after D and B are fixed. The test requires a prime in the reduced class and lower modulus 2/B plus derivative cap M for every original-character twist at every certificate node. Define the bounded first-hit program. A proof that the search succeeds remains a premise. |
| `GRH/Completion/EffectiveTwistRows` (proposed) | **Blueprint from existing object-PRA lemmas.** With canonical queries, choose r at least 8 and 2^r at least 4B, certificate split stage tc=r+542, and cover radius 1/(4B Lcap). `later_observation`, `scheduled_distance`, the uniform derivative cap and `lower_after_error` imply `twistRows` with lower modulus 1/B at every later split stage t>=tc and every later grid point in the guarded rectangle. B, M and the chosen prime are independent of those later choices. The wrapper itself has not been compiled. |
| `GRH/Completion/QuadraticTwistFiniteMoment` (proposed) | **Open iPRA obligation.** Prove a finite quadratic-family second moment for bounded complex coefficients and the marked-count inequality W Z <= 3q Ck D. The report derives the ordinary analytic bound Ck=36k(1+2k)^2 from the reference pair expansion. A filename or conditional sieve theorem is not a derivation of this input. |
| `GRH/Completion/QuadraticTwistFiniteDetector` (proposed) | **Open iPRA obligation.** Certify finite theta folding, the mollifier right-boundary identity, finite strip interpolation with horizontal growth and truncation bounds, the explicit Gamma floor, and a comparison to the literal scheduled tables. Prove that an unmarked candidate passes the fixed rational certificate. The ordinary analytic proof is not an object-PRA proof. |
| `GRH/Completion/EffectiveClassPrimeSupply` (proposed) | **Open iPRA obligation.** Derive D <= 4qk(q+ell) P for the bounded prime count in the required reduced residue class, or an equivalent finite logarithmic-prime-mass statement. The external BMOR estimate supplies an ordinary mathematical route. The plan's involution-class shortcut has a restricted class hypothesis and remains a paper blueprint. |
| `GRH/Completion/EffectiveTwistChoice` (proposed) | **Conditional until the finite analytic inputs are proved.** Use candidate and marked counts, the strict inequality 12Ck q^2 k(q+ell)<W, and the bounded first-hit invariant to produce the first passing prime d<=D. Compose with the certificate-to-rows theorem. Supplies the `twistRows` component of `twistSchema` and the twisted root-sum cap used by `centre_two_sided`; does not supply the separate one-sided comparison or the other RH continuation inputs. |

## Exact row formula

For `e(q,d,o) = entry (table q d) o`, the proposed conclusion is the existing formula

```text
Gamma |-_[PRAAx]
  forall o < succ(count q),
    lower(evaluate(ownTable(q*d,e(q,d,o),J,t),z),1,B)
    AND bounded(deriv(ownTable(q*d,e(q,d,o),J,t),z),M,1).
```

This is explanatory syntax, not a Lean source file. It is intended for canonical rational queries z whose physical argument z+anchor(J) is in the fixed rectangle, and t>=tc.

For a value `(u+iv)/E`, the required row's margin test is `E^2 <= B^2*(u^2+v^2)`. The stronger certificate uses `4E^2 <= B^2*(u^2+v^2)`. A derivative `(x+iy)/F` passes the cap if `x^2+y^2 <= M^2 F^2`. Denominators are positive.

The first-hit program is total even without the missing existence proof; its failure sentinel must not be interpreted as a successful prime.
