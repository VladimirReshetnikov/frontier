# Choosing an unknot recognition method

[Unknot recognition](README.md) · [Library](../README.md)

All four manuscripts concern explicit classical one-component diagrams. They measure different resources. A polynomial bound on a successful sequence of moves does not pay for finding the sequence.

## Algebraic methods

The [diagram compiler](unknot_detection/unknot_detection_report.pdf) prices a checked presentation by the number of retained meridians and the degree after substitutions. The [balanced-block algorithm](unknot_balanced_blocks/unknot_balanced_blocks.pdf) supplies a concrete family of presentations. A cap $\lambda$ cuts a positive underpass length $\ell_i$ into $\lceil\ell_i/\lambda\rceil$ blocks. The block equations determine each internal meridian from the preceding checkpoint. The nonabelianity test needs only the original seeds, since commuting seeds would generate a commuting image everywhere.

The two extreme caps check the objective. Cap one makes the proxy $2n$. Taking the longest run as cap leaves one block per run. At intermediate caps the count is a step function and the degree price increases. Thus only the starts of the constant-count intervals need testing. The [binary-length theorem](unknot_balanced_blocks/unknot_balanced_blocks.tex) bounds the number of candidates and gives a fully polynomial approximation scheme for the **logarithmic proxy**. An approximation to the exponent need not be a multiplicative approximation to the runtime. The compiler retains its exact explicit scan.

## Two independent parameters

- [Open resolutions](unknot_trees/unknot_trees.pdf) use the spanning-tree count $T$ of the unsigned checkerboard graph. The connected scan gives deterministic time polynomial in the crossing count times $T^{\omega_2+\epsilon}$. The sparse alternative is Las Vegas and incurs an additional subexponential factor. The numerical conversion depends separately on the planar tree estimate and the chosen matrix exponent.
- [Short products](unknot_width/unknot_width.pdf) saturate a finite table in a quotient where meridians square to one. The test can transport a long sequence if all the required words remain short. The quasipolynomial target for general diagrams still requires a one-sided width hypothesis or other geometric control. A short move count alone does not bound the length of the words carried along the moves.

A bridge count is visible in the input. A good sequence of moves is a witness to be found or simulated. A checkerboard tree count is a graph statistic. None of these parameters can stand in for another without a reduction. Keep the four papers as separate algorithms. The new proof concerns scheduling. It does not establish the open width hypothesis or independently verify the external topological criteria.
