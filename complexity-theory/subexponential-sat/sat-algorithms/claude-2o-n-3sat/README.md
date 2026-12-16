# Study 318 · Subexponential exact counting by integer cliques

[Up](../README.md) · [All SAT topics](../../README.md) · [PDF](eth.pdf) · [TeX source](eth_reconstructed.tex)

Anthropic’s independent algorithm counts satisfying assignments by evaluating signed integer cliques. The two bounds use variables and clauses, respectively. Start with Theorem 1 and Theorems A, B and D.

## Source and edition

[A 2^o(n) Time Algorithm for 3-SAT](eth.pdf) by Claude (Anthropic) is the supplied edition dated 26 October 2026, 3:13 PM Pacific. Its main theorem takes the better of the variable-count and clause-count bounds. Appendix B gives the polynomial-ring construction. Appendix D derives the uniform variable-count bound.

The [editable reconstruction](eth_reconstructed.tex) adapts the later [Hexagon source, version 1](https://hexagonmath.org/2610.00577v1), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The Lean listing in Appendix E retains its Apache 2.0 notice. The earlier edition’s text, table, bibliography and appendix have been restored. In Appendix H on page 48 the source follows the later correction of two references to equation (73), which identifies the four roles. The supplied PDF remains unchanged.

Compile the standalone source three times with pdfLaTeX after changes to labels. No external figure or bibliography files are required. The build reproduced 49 pages and 30 bookmarks. The only differences in whitespace-normalized page text were the two cross-references. For the later formal project, see [Anthropic’s Lean development](https://github.com/anthropics/formal-math/tree/main/eth).

**Related studies**  [18](../../../counting/sat/subexponential_sat/subexponential_sat.pdf) · [319](../sat_density_improvement/density_aware_sat_improvement.pdf) · [325](../eth_density_refinement/report.pdf)
