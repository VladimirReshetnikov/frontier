# Hitting Set at the SAT rate and the low end of the Max-SAT distribution

The paper gives two deterministic results for fixed rank or width d. Write R(K) = K log log K / sqrt(log K).

- **Hitting Set.** Find a set of size at most k in time 2^O_d(R(k)) times an input polynomial. Allowing q missed sets changes the parameter to k+q. Nonnegative b-bit element costs add O_d(b) in the exponent.
- **Bounded-width Max-SAT.** For every 0 ≤ j ≤ q, count assignments violating exactly j constraints. The parameter is n+q, even for dense instances. The paper also treats nonnegative penalties.

Use the PDF for reading. The LaTeX source includes all figures and references. The results are research claims supported by paper proofs. Their fast steps depend on the quantitative contraction theorem specified in Section 2 or on the integer clique theorem in Appendix A. Only the first route supplies polynomial space. Neither external proof has been rebuilt here. The Hitting Set solver counts codes internally and does not give exact counts of distinct hitting sets.

## Reading order

Sections 2 and 3 give the joint low-weight counter. Section 4 gives disjoint sparsification. Section 5 recovers minimal hitting sets using private edges. Section 6 explains why violation counts retain their multiplicities. Section 7 handles binary costs. Appendix B collects the algorithm in execution order.

## Reproduce the checks

Python 3.10 or newer, with assertions enabled, suffices. From this directory run `make check`. Alternatively run the four commands in order and compare their concatenated standard output with `checks.txt`.

```sh
python3 -B sketch.py
python3 -B verify.py
python3 -B algebra.py
python3 -B network.py
```

- `sketch.py` builds interval certificates using exact integer comparisons and a truth table for the count oracle. It enumerates distinct parity masks using the fact that zero draws can pad any support of size at most the number of draws.
- `verify.py` tests disjoint branches with private markers, all families of triples on five vertices, a shared matrix, parity expansions and code multiplicities.
- `algebra.py` combines certified low levels of two lists in the ring of multilinear Boolean polynomials. It also checks extension-ring coefficient recovery against ordinary multiplication.
- `network.py` enumerates the wires of small profiled incidence networks, including invalid binary encodings and cells with no wires.

These programs illustrate and test the reductions. They use exhaustive operations in place of the fast external algorithms. They should only be run on small examples.

## Rebuild

Run `make paper` with pdfLaTeX and standard TeX Live packages including Latin Modern, AMS, mathtools, microtype, fancyhdr, xcolor, titlesec, enumitem, booktabs, tabularx, TikZ and hyperref. Three LaTeX passes are used. PDF metadata may vary. Check the unmodified distribution first with `sha256sum -c SHA256SUMS`.

The source notes give links and the external theorem identifiers. The references and tests are dated December 13, 2026.

