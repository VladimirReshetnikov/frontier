# Source map and dependency boundary

The following files were retrieved from the supplied ProveIt GitHub repository (`main`) through its GitHub connector, on 2026-11-28. Blob IDs identify the exact file contents returned. Links are navigational (the branch may subsequently change); the blob hashes provide the content fingerprints.

Base: https://github.com/VladimirReshetnikov/ProveIt/tree/main/Analysis/GeneralizedRiemannHypothesis/

| Relative path | Git blob SHA | Role |
|---|---|---|
| `Lean/grh/README.md` | `17adccf139e062c3cf59658b6176d302b1963acb` | theorem statements and reported upstream checks |
| `Lean/grh/GUIDE.md` | `c0dd5155ee6cd7acd7f3b2e24e4bc2993561a0ab` | overall proof architecture |
| `Lean/grh/src/Main.lean` | `1adf4187a938510363cdb0dde0a6d628ff39c600` | `riemannHypothesis`, `LFunction_ne_zero_of_half_lt_re`, `LFunction_eq_zero_re`, `LFunction_eq_zero_re_of_isPrimitive` |
| `Lean/grh/src/Statements.lean` | `1cd1bce93344065936b2b392b23306254e0785ef` | exact statements in Mathlib's vocabulary |
| `Lean/grh/src/New/Reduction/OneSidedBound.lean` | `5af4fc38ba0f457b395de3b4dc387437511e3993` | `eventually_primeRemainder_le_rpow`, `grh`; original analytic endgame |
| `Lean/grh/src/New/Reduction/Zeros/PrimeError.lean` | `79cda7c15e646349c7c614ecde90943642637085` | `primeRemainder`, `LSeries_lambdaKResidueClass_eq_add_logDerivMean`, `integral_primeRemainder`, `tendsto_logDerivMean_residue`, `isPolar_primeRemainder` |
| `Lean/grh/src/New/Reduction/Zeros/Criterion.lean` | `5c06362a50e044d491423fb3d830bae6a50c0075` | `New.LFunction_ne_zero_of_primeRemainder_le` |
| `Lean/grh/src/New/Reduction/Zeros/PrimeCutoff.lean` | `e028db9eef508cc20b186afc3e8bb29490772c75` | `eventually_exists_primeRemainder_signed_window`; contrast with simultaneous almost-periodic returns |
| `docs/guide/README.md` | `c45e4c5a6fec73ca53fd336f11cdedd9555fcca1` | guide provenance and limitations |
| `docs/guide/chapters/transform.tex` | `e7937da658b6038668972a67096f4420aff61330` | ramp Mellin transform and zero residues |
| `docs/guide/chapters/normalization.tex` | `abafa863a2ea8b74dd8d7563007b18e0f6909934` | ramp normalization and relation to character-specific observables |

## Mathematical dependency diagram

```
Main.lean: strip GRH for primitive characters
    + classical functional equation, zero count, Hadamard product
    + PrimeError.lean idea: ramp kernel and logarithmic derivative residues
          -> absolutely convergent character-wise zero expansion
    + fixed-modulus prime number theorem
          -> exact leading prime-square correction; prime-only observable
    + compact torus recurrence and finite character orthogonality
          -> universal synchronization and positive semidefinite kernel
    + two-term zero count + Stieltjes integral and Mellin integral
          -> universal cusp + log conductor
    + annihilator duality on unit group quotients
          -> exact prime-power edge weights and CRT graph
```

The new proof is a human-readable theorem conditional only on Dirichlet GRH among unproved inputs in the standard literature. The supplied repository is used as the proposed proof of this premise; no fresh Lean or independent-kernel check of it was performed. The background classical analytic theorems are used by reference, not reproved from first principles. The exact finite identity tests do not check the analytic theorem.
