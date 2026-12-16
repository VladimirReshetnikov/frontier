# Tensor network contraction

[Complexity theory](../../README.md) · [Tensor rank and conversion](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Start with the graph minor condition, then inspect degree parity, cut capacities and decomposition at articulation points. For simulation of quantum circuits see [Quantum simulation](../../algebra-and-transforms/quantum-computation/README.md). For Boolean networks whose graphs grow with the wire count see [Study 360 on balanced rectangular grids](../../subexponential-sat/adaptive-contraction/balanced_grids/balanced_grids.pdf).

**Reading order.** The minor threshold and parity law concern fixed graphs. For varying edge dimensions read the articulation results followed by the theta-network case.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 161 | [Articulation laws for block tensor networks](proveit_complexity_dec02/README.md) | Articulation composition and weighted cycles yield conditional exact exponents for block networks and matrix chains. A separate parameter certificate sharpens Exact Triangle. | [PDF](proveit_complexity_dec02/paper.pdf) · [TeX](proveit_complexity_dec02/paper.tex) |
| 162 | [Variable bond dimensions on theta networks](anisotropic_theta_complexity/README.md) | Weighted cycle bounds determine the arithmetic contraction exponent for theta networks with controlled endpoint widths. The paper also optimizes serial contraction schedules. | [PDF](anisotropic_theta_complexity/paper.pdf) · [TeX](anisotropic_theta_complexity/paper.tex) |
| 163 | [A minor threshold for tensor contraction](subcubic_tensor_complexity_2026-12-02/README.md) | A forbidden-minor classification locates a gap in the spectrum of tensor contraction exponents under rectangular multiplication inputs. | [PDF](subcubic_tensor_complexity_2026-12-02/paper.pdf) · [TeX](subcubic_tensor_complexity_2026-12-02/paper.tex) |
| 164 | [A parity law for tensor contraction](tensor-contraction-parity/README.md) | The worst contraction exponent depends on the parity of the maximum degree in graphs without a K4 minor. | [PDF](tensor-contraction-parity/papers/tensor_contraction.pdf) · [TeX](tensor-contraction-parity/papers/tensor_contraction.tex) · [Shared files](../../../source-manifests/bundles/asymptotic_complexity_research_2026-12-02_2/README.md) |

See also [104 · Quantum simulation by interaction cycle rank](../../algebra-and-transforms/quantum-computation/interaction_cycle_rank_simulation/paper.pdf).

## Related topics

[Tensors, matrices and data movement](../rank-and-data-movement/README.md) · [Graph tensors and shared resources](../graph-tensors/README.md) · [Tensor conversion rates and decision problems](../conversion/README.md) · [Coarsening and tensor spectra](../coarsening/README.md) · [Quantum simulation and observables](../../algebra-and-transforms/quantum-computation/README.md)
