# Reconstruction from prime samples

[Analytic number theory and L-functions](../README.md) · [Library](../../../README.md) · [Source dates](../../../REGISTRY.md)

Which observations at primes determine an unknown character, a sparse mixture or a measure? The discrete models use a dictionary of characters. The continuous model samples the Fourier transform at logarithms of primes.

## Papers and reading order

Compare magnitude recovery and severe erasures before allowing sparse mixtures. For mixtures the small-bias population under Dirichlet GRH permits sampling without replacement. Check the decoding cost and the subgroup obstruction separately. Fourier sampling at prime logarithms instead concerns a general measure and the tail conditions for recovering it.

| Study and reading guide | Research question and result | Files |
| --- | --- | --- |
| [Study 304 · Dirichlet characters from sparse magnitude samples](dirichlet_magnitude_recovery/README.md) | Magnitudes on any nonconstant real polynomial schedule to the right of one identify a finite primitive Dirichlet packet despite constant calibration and finitely many Euler omissions. Under Dirichlet GRH, polylogarithmically many noisy readings suffice for a single character of bounded conductor. The recovery-after-erasure paper strengthens the uniqueness guarantee to arbitrary retained sets of positive upper density. | [PDF](dirichlet_magnitude_recovery/dirichlet_magnitude_recovery.pdf) · [TeX](dirichlet_magnitude_recovery/dirichlet_magnitude_recovery.tex) |
| [Dirichlet magnitudes after almost complete erasure](magnitude_rigidity_2026-11-29/README.md) | For any nonconstant real polynomial schedule with real part fixed above one, distinct primitive Dirichlet packets agree in calibrated magnitudes only on a density-zero set, even with finite Euler omissions. Smooth limiting laws give the sharp finite-dictionary budget s+2e < 1 for erasure fraction s and error fraction e. This extends sparse magnitude recovery to every retained set of positive upper density. | [PDF](magnitude_rigidity_2026-11-29/paper/magnitude_rigidity.pdf) · [TeX](magnitude_rigidity_2026-11-29/paper/magnitude_rigidity.tex) |
| [Tail thresholds for Fourier sampling at prime logarithms](prime-sampling/README.md) | With finite moment of weight exp(π\|u\|/2−C\|u\|/log^k(e+\|u\|)), C > 0, samples at prime logarithms in one reduced progression determine a finite complex measure when k > 1. For 0 < k ≤ 1 distinct smooth positive densities can agree even at all prime-power logarithms. | [PDF](prime-sampling/prime_sampling.pdf) · [TeX](prime-sampling/prime_sampling.tex) · [Shared files](../../../source-manifests/bundles/proveit_threshold_results_2026-11-28/README.md) |
| [Study 313 · Sparse Dirichlet mixtures from nearly linear prime samples](prime-sparse-recovery/README.md) | Under Dirichlet GRH, a mixture of k characters in a dictionary of size D admits stable recovery from order k log(eD) log²(2k) distinct prime samples for fixed accuracy. Exhaustive decoding approaches the sharp worst-case corruption fraction 1/(4k) for dictionaries with the subgroup obstruction. | [PDF](prime-sparse-recovery/papers/prime_sparse_recovery.pdf) · [TeX](prime-sparse-recovery/papers/prime_sparse_recovery.tex) · [Shared files](../../../source-manifests/bundles/symplectic_information_and_prime_recovery_2026-11-28/README.md) |

## Related topics

[Distinguishing complete Euler factors](../euler-agreement/README.md) · [Detecting zeta zeros through primes and subfields](../zeta-detection/README.md) · [Queries, testing and Boolean degree](../../../complexity-theory/computation-and-information/query-complexity/README.md) · [Record discrepancies in prime races](../prime-races/README.md) · [Prime splitting, field recovery and preimage trees](../../number-fields/prime-splitting/README.md)
