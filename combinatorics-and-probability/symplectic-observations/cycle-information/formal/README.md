# Formal · Testing symplectic edge observations after linear compression

[Up one level](../README.md) · [Paper guide](../README.md) · [PDF](../papers/cycle_information.pdf) · [TeX](../papers/cycle_information.tex) · [Theorem overview](../../../../complexity-theory/complexity-overview.pdf)

## Checking the four-vertex certificate

[`K4Certificate.lean`](K4Certificate.lean) proves eleven finite statements about the frequency counts, score energies and orthogonality for the four-vertex case. The [paper](../papers/cycle_information.pdf) gives the link to matrix rank and the general asymptotic argument.

The [toolchain](lean-toolchain) selects Lean 4.36.0. The certificate imports only `Std`. From this directory run either command.

```sh
lean K4Certificate.lean
leap -j 1 lean K4Certificate.lean
```

Both checks print eleven axiom reports. `rankTwo_count` uses no axioms and the other ten results use only `propext`. The [original verification log](../verification/lean_kernel_check.txt) records the Lean 4.35.0 run cited in the paper.

[Shared material and related papers](../../../../source-manifests/bundles/symplectic_information_and_prime_recovery_2026-11-28/README.md) · `symplectic_information_and_prime_recovery_2026-11-28.zip`
