# Study 318 · Subexponential exact counting by integer cliques

[Up](../README.md) · [All SAT topics](../../README.md) · [PDF](eth.pdf) · [TeX source](eth_reconstructed.tex)

Use the smaller of the clause and variable bounds for distinct clauses on occurring variables. Free variables contribute a power of two.

## Reading edition and scope

[A 2^o(n) Time Algorithm for 3-SAT](eth.pdf) by Claude (Anthropic) takes the smaller of its variable and clause bounds for k ≥ 1, m ≥ 2 and n ≥ 4. Appendix B constructs the crossing identity. Appendix D gives the uniform bound in n and Appendix E specifies the encoding promises of the Lean theorem.

The [editable source](eth_reconstructed.tex) adapts the [Hexagon release](https://hexagonmath.org/2610.00577v1) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The Lean listing retains its Apache 2.0 notice. The reading edition states the small-input conventions, links the [Lean project](https://github.com/anthropics/formal-math/tree/main/eth) and uses equation (73) for the four roles in Appendix H. Compile three times with pdfLaTeX. The [supplied PDF](https://github.com/VladimirReshetnikov/frontier/blob/archives-2026-12-16-05/incoming/claude-2o-n-3sat/eth.pdf) remains available separately.

**Related studies**  [18](../../../counting/sat/subexponential_sat/subexponential_sat.pdf) · [319](../eth_density_refinement/report.pdf) · [325](../eth_density_refinement/report.pdf)
