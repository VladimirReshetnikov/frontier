# Review of the mathematical reduction

This review records concrete issues checked and resolved before release.
It is not independent peer review or formal verification.

## Statements checked

1. The rank theorem concerns exact asymptotic rank over Q.
2. A universal asymptotic-rank bound is applied only to fixed bounded tensors,
   never directly as an ordinary-rank bound on the growing full kernel.
3. A fixed finite palette allows separately certified powers and only a
   constant number of leftover coordinates.
4. Padding local rank up to local side allows the time recurrence to be
   bounded by a constant times the product of ranks per level.
5. Sequential rank branches retain a geometric stack of arrays, giving
   linear table storage.
6. Finite-state boundary conditioning sums over every shared state and keeps
   the original order within blocks.
7. Spatial cuts retain all physical vertices, including separator singletons.
8. Bounded component size, degree, alphabets, and local palette yield finitely
   many conditional tensors; graph isomorphism is unnecessary.
9. The planar separator charging argument gives fewer than
   16 Delta n / sqrt(b) deleted edges.
10. Integer arrays and a fixed kernel give answer bit length O(B+n).
11. Fixed rational rank coefficients can be cleared and divided exactly.
12. Weighted automata sum runs. Boolean acceptance requires a deterministic
   recognizer or prior determinization of the fixed machine.
13. Bilinearization bounds rank by twice the number of multiplication gates.
14. Binary block encoding and padding preserve the exponent arbitrarily
   closely, with the machine fixed before its input lengths vary.
15. Sign-parity expansion and a final accepting sink give the stated
   nonnegative weighted-machine extension.

## Corrections incorporated during review

- The general bit-lifting lemma explicitly assumes an exponential number
  of boundary branches, so partial-sum precision remains O(B+n).
- The one-machine compiler sequence has one absolute polynomial overhead
  degree, independent of the adaptively selected certificate.
- Adaptive modular constant preparation is bounded by
  poly(n) M(B+n), including constants whose descriptions exceed the
  working modulus length.
- Prepared modular tables are charged poly(n)(B+n) bits, rather than only
  poly(n) bits.
- The optimal-exponent claim is restricted to rational arithmetic circuits;
  it is not a lower bound for unrestricted bit algorithms.
- Existing product-domain and Kronecker-scaling methods are explicitly
  credited. The claim is a structural extension with joint guarantees.
- The newly supplied dense-counting paper was compared and cited.

## Executed checks

The structural checker passes 36,300 exact rational assertions.
The separate evaluator checker passes the cases listed in its checks.txt,
including modular reconstruction and invalid-certificate rejection.
The parent session reran both complete suites from the final artifact tree.

No empirical result is used to infer an asymptotic bound. The delivered
programs implement exact small instances and accept finite rank certificates;
they do not discover the theoretical universal-rank certificates.
