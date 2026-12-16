# Automata, search and proof systems

[Complexity theory](../../README.md) · [Computation and information](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Source archive dates](../../../REGISTRY.md)

Check the available information first. The papers distinguish a faithful alphabet encoding, explicit circuits, a violated constraint and a single message in an interactive proof.

## Papers

The numbers match the [overview](../../complexity-overview.tex). Follow a title for supporting programs and data.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 31 | [The cost of a binary alphabet](automata_logspace_nc_pit/README.md) | Compare exact-image binary encodings, unrestricted liveness simulations and prime-field tests with explicit workspace costs. | [PDF](automata_logspace_nc_pit/automata_logspace_nc_pit.pdf) · [TeX source](automata_logspace_nc_pit/automata_logspace_nc_pit.tex) |
| 32 | [Total search and the cost of oracle access](tfnp_equilibria_oracle_lp/README.md) | Count actual leaves and endpoints with pinned witnesses. Compare linear verifiers, dense gates and post-reduction size bounds. | [PDF](tfnp_equilibria_oracle_lp/tfnp_equilibria_oracle_lp.pdf) · [TeX source](tfnp_equilibria_oracle_lp/tfnp_equilibria_oracle_lp.tex) |
| 33 | [When can a sum-check message recover its parent?](unitarity_and_sumcheck/README.md) | Test transcript dependence, cut dimension and simulation with a bounded causal cone. | [PDF](unitarity_and_sumcheck/unitarity_and_sumcheck.pdf) · [TeX](unitarity_and_sumcheck/unitarity_and_sumcheck.tex) |

## Automata, space and computational models · 54–57

Compare paging with cell-by-cell replay for RAM simulation. For two-way automata, distinguish positive recognition of a concatenation from recognition of its complement.

**Reading order.** Compare the serial replay and paging simulations. The word segmentation results in study 57 complement the fixed-alphabet simulation in study 31.

Study numbers follow [Parts V and VI of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 54 | [Model checking, tropical systems and shortest paths](model_checking_tropical_shapley_apsp_2026-12-01/README.md) | Connects parity and mean-payoff games to model checking, max-plus systems and Shapley games. Separate reductions cover min-plus convolution and knapsack. | [PDF](model_checking_tropical_shapley_apsp_2026-12-01/paper.pdf) · [TeX](model_checking_tropical_shapley_apsp_2026-12-01/paper.tex) |
| 55 | [Serial replay and switching costs](random_access_space_2026-12-02/serial-memory-checks/README.md) | The replay argument treats cap-independent input access and a controller switching between multiple tapes. | [PDF](random_access_space_2026-12-02/paper.pdf) · [TeX](random_access_space_2026-12-02/paper.tex) · [Shared files](../../../source-manifests/bundles/asymptotic_complexity_research_2026-12-02_2/README.md) |
| 56 | [Space simulation by paging and replay](random_access_space_2026-12-02/README.md) | The paging and serial proofs share the RAM and one-head exponents. Their interface assumptions differ. | [PDF](random_access_space_2026-12-02/paper.pdf) · [TeX source](random_access_space_2026-12-02/paper.tex) |
| 57 | [Two-way state costs of word segmentation](word_segmentation/README.md) | Kleene star, projection and identifying two letters incur double-exponential deterministic state costs. | [PDF](word_segmentation/word_segmentation.pdf) · [TeX](word_segmentation/word_segmentation.tex) |

## Further results · 264–265, 268–269

Study 265 answers the fixed-square question left in Study 57 and sharpens its binary Kleene-star rate. Compare Studies 31 and 264 for exact encodings versus ambiguity on unrestricted input. The binary-cycle construction below isolates the effect of adding one transition.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 264 | [Ambiguity versus states in two-way automata](two_way_ambiguity/README.md) | A binary one-way source with a single branching row forces exponential growth of either state count or accepting computations in a two-way simulator. The paper also separates recognition from exact syntax checking. | [PDF](two_way_ambiguity/two_way_ambiguity.pdf) · [TeX](two_way_ambiguity/two_way_ambiguity.tex) |
| 265 | [Fixed powers, Kleene star and hidden positions](hidden_cuts/README.md) | An interval-product argument bounds finite concatenation and fixed powers. Binary cut encodings give sharper double-exponential rates for Kleene star and tower bounds for alternating choices. | [PDF](hidden_cuts/hidden_cuts.pdf) · [TeX](hidden_cuts/hidden_cuts.tex) |
| 268 | [Information complexity of Euclidean Ramsey recognition](../../../ramsey-theory/euclidean/ramsey-recognition/ramsey_recognition_research/README.md) | Under the tensor criterion, approximation-oracle recognition has the strong Weihrauch degree of deciding whether a binary stream has finitely many ones. Supplying the full ideal of coordinate relations instead gives a terminating algebraic algorithm. | [PDF](../../../ramsey-theory/euclidean/ramsey-recognition/ramsey_recognition_research/paper.pdf) · [TeX](../../../ramsey-theory/euclidean/ramsey-recognition/ramsey_recognition_research/paper.tex) |
| 269 | [Binary cycles with one branching transition](binary-cycle-liveness/README.md) | A single branching row on a binary cycle suffices for exponential two-way determinization and complementation costs under the relation-liveness bounds. | [PDF](binary-cycle-liveness/binary_liveness.pdf) · [TeX](binary-cycle-liveness/binary_liveness.tex) · [Shared files](../../../source-manifests/bundles/distinguishing_primes_and_binary_automata/README.md) |
| 317 | [Computing entropy rates and matrix pressure](entropy_pressure/README.md) | Fixed hidden dimension allows polynomial time in the requested bits. A four-symbol near-uniform source gives counting hardness in variable dimension. | [PDF](entropy_pressure/entropy_pressure.pdf) · [TeX](entropy_pressure/entropy_pressure.tex) |

Study 317 separates bit complexity from exact formula size. For comparison see [binary channels](../population-recovery/binary_information_channels_2026-12-03/README.md) and the [scalar attention paper](../../matrices/matrix-products/attention-loss/README.md).

## Related topics

[Boolean and arithmetic circuits](../circuits/README.md) · [Counting and lower bounds for dense circuits](../cnf-counting/README.md) · [Sign-rank of projective incidence](../sign-rank/README.md) · [Queries, testing and Boolean degree](../query-complexity/README.md) · [Channel inference and population recovery](../population-recovery/README.md) · [Equilibria and stochastic games](../../games-and-optimization/games/README.md)

[Boolean and arithmetic circuits](../circuits/README.md) · [Projected counting and sampling](../../counting/projected-counting/README.md)
