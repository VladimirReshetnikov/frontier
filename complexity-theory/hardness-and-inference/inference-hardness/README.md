# Gaussian, optical and local inference

[Complexity theory](../../README.md) · [Hardness and exact inference](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Look here for one marginal, a hidden normalization, optical probabilities, Gaussian orthants and observations near tractable parameter values.

Study numbers follow [Parts V and VI of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 233 | [Inverse assignment inference near uniformity](inverse-assignment/README.md) | Local Taylor inversion transfers permanent hardness to assignment marginals and maximum entropy despite a well-conditioned inverse Jacobian. | [PDF](inverse-assignment/inverse_assignment_inference.pdf) · [TeX](inverse-assignment/inverse_assignment_inference.tex) · [Shared files](../../../source-manifests/bundles/complexity_transfers_2026-12-02/README.md) |
| 234 | [A single Gaussian orthant](gaussian_orthant_complexity/README.md) | Common-factor separation extracts the permanent from one orthant probability and gives smooth hardness for nearly orthogonal solid angles. | [PDF](gaussian_orthant_complexity/paper.pdf) · [TeX](gaussian_orthant_complexity/paper.tex) |
| 235 | [Exact inference near a Gaussian density](gaussian_inference_research/README.md) | A permanent encoding makes normalizers and high moments hard despite Gaussian proximity, strong conditioning and exact agreement of lower moments. | [PDF](gaussian_inference_research/paper.pdf) · [TeX](gaussian_inference_research/paper.tex) |
| 236 | [Gaussian leaf variance after random observations](gaussian_random_observations_complexity/README.md) | Random observation patterns induce conditional smooth hardness for one leaf even under strong conditioning. Short rooted walks supply approximation algorithms. | [PDF](gaussian_random_observations_complexity/paper.pdf) · [TeX](gaussian_random_observations_complexity/paper.tex) |
| 237 | [Gaussian moment matching with hard normalization](gaussian-moment-hierarchy/README.md) | Positive quadrature and parity filters keep all lower joint moments Gaussian while the normalizer and one higher moment encode the permanent. | [PDF](gaussian-moment-hierarchy/gaussian_moment_hierarchy.pdf) · [TeX](gaussian-moment-hierarchy/gaussian_moment_hierarchy.tex) · [Shared files](../../../source-manifests/bundles/proveit_three_player_games_and_gaussian_moments_2026-12-01/README.md) |
| 238 | [Local optical transition probabilities](local-optical-probabilities/README.md) | A leading Taylor coefficient proportional to the squared permanent forces conditional hardness of multiplicative approximation near the identity interferometer. | [PDF](local-optical-probabilities/local_optical_probability.pdf) · [TeX](local-optical-probabilities/local_optical_probability.tex) · [Shared files](../../../source-manifests/bundles/local_probabilities_and_rational_rank/README.md) |
| 239 | [One assignment marginal near uniformity](local_inference_hardness_2026-11-30/README.md) | Balancing and logarithmic derivatives recover a generic permanent from one local assignment probability, including near uniform weights. | [PDF](local_inference_hardness_2026-11-30/paper.pdf) · [TeX](local_inference_hardness_2026-11-30/paper.tex) |

## Further results · 297–301

Compare the observable, precision model and hardness premise before transferring a bound between optical amplitudes, sign correlations, volume and moment computations.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 297 | [Entanglement depth and the cost of a photon coincidence](schur_photon_complexity/README.md) | A permanent restriction of one collision-free probability quantifies the effect of internal dimension and entanglement depth. The paper also classifies entanglement partitions at Schur–Weyl vertices. | [PDF](schur_photon_complexity/main.pdf) · [TeX](schur_photon_complexity/main.tex) |
| 298 | [The support of depth-three linear optics](three-layer-optics/README.md) | Signed perfect matchings encode exact suppression for three layers of balanced beam splitters. A polynomial-time classical generator of the correct support would collapse the polynomial hierarchy to its second level. | [PDF](three-layer-optics/three_layers.pdf) · [TeX](three-layer-optics/three_layers.tex) · [Shared files](../../../source-manifests/bundles/three_layers_and_unit_circle/README.md) |
| 299 | [Exact volume arbitrarily close to a Euclidean ball](smooth-volume-hardness/README.md) | An analytic strictly convex body with curvature arbitrarily close to one encodes a permanent in its normalized volume. Rational volume is counting-hard, and the cited circuit premise gives a superpolynomial arithmetic lower bound. | [PDF](smooth-volume-hardness/smooth_volume_complexity.pdf) · [TeX](smooth-volume-hardness/smooth_volume_complexity.tex) · [Shared files](../../../source-manifests/bundles/ising_locality_and_smooth_volume_2026-11-30/README.md) |
| 300 | [Extremal Gaussian sign parity and permanent hardness](gaussian_parity_research_2026-12-02/README.md) | Signed permutations attain the extremal parity correlation under an operator-norm bound. The first nonzero Taylor term contains a permanent, giving counting hardness for polynomial-bit approximation and conditional lower bounds for smooth exact circuits. | [PDF](gaussian_parity_research_2026-12-02/gaussian_parity.pdf) · [TeX](gaussian_parity_research_2026-12-02/gaussian_parity.tex) |
| 301 | [Connected correlations of stationary Gaussian squares](stationary-cumulants/README.md) | A degree-three covariance graph suffices to encode Hamiltonian cycles in an exact cumulant. Comparable positive parameters admit efficient randomized approximation. | [PDF](stationary-cumulants/stationary-cumulants.pdf) · [TeX](stationary-cumulants/stationary-cumulants.tex) · [Shared files](../../../source-manifests/bundles/mathematical_research_notes/README.md) |

## Additional studies in Part VI

The nearest-zero paper gives a complexity barrier on flat tori of varying dimension. The symplectic observation paper compares efficient tests after different forms of linear compression.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 305 | [Hardness of finding the nearest torus eigenfunction zero](../../../analysis/fourier-support/nearest-zero-hardness/README.md) | For growing dimension, approximating the nearest zero of a positive rational cosine sum within a fixed factor is NP-hard even at eigenvalue nine with frequencies on at most six coordinates. Counting nearest zeros is #P-hard even given one minimizer. | [PDF](../../../analysis/fourier-support/nearest-zero-hardness/fourier_radius.pdf) · [TeX](../../../analysis/fourier-support/nearest-zero-hardness/fourier_radius.tex) · [Shared files](../../../source-manifests/bundles/euler_agreement_and_fourier_zeros/README.md) |
| 312 | [Testing symplectic edge observations after linear compression](../../../combinatorics-and-probability/symplectic-observations/cycle-information/README.md) | For binary cliques of size s growing more slowly than √n in symplectic dimension 2n, all cycle parities retain asymptotically one quarter of the leading testing information. A subclique summary can retain nearly every independent linear coordinate yet lose all distinguishing power at an explicit sample size. | [PDF](../../../combinatorics-and-probability/symplectic-observations/cycle-information/papers/cycle_information.pdf) · [TeX](../../../combinatorics-and-probability/symplectic-observations/cycle-information/papers/cycle_information.tex) · [Shared files](../../../source-manifests/bundles/symplectic_information_and_prime_recovery_2026-11-28/README.md) |


## Related topics

[Matching and spanning tree hardness](../matching-hardness/README.md) · [Expected determinants and independence](../expected-determinants/README.md) · [Spin systems and local observables](../spin-models/README.md) · [Channel inference and population recovery](../../computation-and-information/population-recovery/README.md)
