# Laplace cancellation on short windows

[Analysis and special functions](../README.md) · [Library](../../README.md) · [Source dates](../../REGISTRY.md)

A Laplace transform analytic near zero forces local cancellation far along the positive ray. The key choices are the accuracy target and whether a single schedule must work for every input function.

## Papers and reading order

Begin with inverse powers and logarithmic windows. The simultaneous theorem gives optimal finite sample counts, and the stretched-exponential theorem replaces log T by T^θ for accuracy exp(−T^θ).

| Study and reading guide | Research question and result | Files |
| --- | --- | --- |
| [Cancellation windows at stretched-exponential accuracy](cutoff_frontier/README.md) | For polynomially bounded real functions with Laplace transform analytic near zero, a window of length h(T) guarantees a value at most exp(−T^θ) eventually for every function exactly when h(T)/T^θ tends to infinity, for fixed θ > 0. A Schwartz function with a spectral gap proves necessity. This extends the inverse-power accuracy criterion in the logarithmic cutoff paper. | [PDF](cutoff_frontier/cutoff_frontier.pdf) · [TeX](cutoff_frontier/cutoff_frontier.tex) |
| [Sharp logarithmic windows for local Laplace cancellation](logarithmic_cutoff/README.md) | For any fixed inverse-power tolerance, a window schedule works eventually for every polynomially growing real function with Laplace transform analytic at zero exactly when its length divided by log T tends to infinity. A logarithmic window suffices for a fixed finite family. | [PDF](logarithmic_cutoff/logarithmic_cutoff.pdf) · [TeX](logarithmic_cutoff/logarithmic_cutoff.tex) |
| [Simultaneous cancellation with finitely many samples](logarithmic_window_cancellation/README.md) | For d polynomially growing functions with Laplace transforms analytic at zero, one positive density on a logarithmic window achieves any prescribed inverse-power accuracy simultaneously. Its averages require at most d+1 weighted samples, or d under continuity, and both bounds are sharp. | [PDF](logarithmic_window_cancellation/report.pdf) · [TeX](logarithmic_window_cancellation/report.tex) |

## Related topics

[Positive filters with prescribed transform zeros](../positive-filters/README.md) · [Infinite series and universal sampling](../series-and-sampling/README.md)
