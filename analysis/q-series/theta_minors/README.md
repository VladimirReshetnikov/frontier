# Minors of the Andrews–Gordon products

The article treats two families of determinants of partition products, their exact coefficient support, a correction for mixed moduli, and the total nonnegativity question for the Bailey matrix. Theorems 1.1 and 1.2 give the support laws. Theorem 2.2 answers the kernel question. Theorem 3.1 treats the polynomial normalization. Theorem 5.2 gives the positive sums.

## Reading and rebuilding

Open `theta_minors.pdf` for the paper. Its complete LaTeX source is `theta_minors.tex`. A standard TeX Live installation with the packages listed in the preamble suffices. From the extracted directory run the following commands.

```sh
pdflatex -halt-on-error theta_minors.tex
pdflatex -halt-on-error theta_minors.tex
```

The bibliography is inline. The source has no figure dependencies.

## Exact finite checks

Run `python3 verify.py` with Python 3.9 or later and assertions enabled. Only the standard library is used. The expected output is in `checks.txt`. Computations use lists of integers with degrees starting at zero. They check direct product expansions, finite identities, central Gaussian minors and the hook expansion. A full run can take a few minutes. The article gives the proofs for all degrees.

## Source reviewed

[Vladimir Reshetnikov, q-Series and Inverse q-Analogs, Part III](https://github.com/VladimirReshetnikov/ProveIt/tree/main/Analysis/FabiusFunction/docs/semi-formalized-research-frontiers/drafts/exponents-and-q-series/q_pochhammer_q_binomial_monograph/)

The following Git blob identifiers describe the source units consulted. They are file hashes, not commit hashes.

| TeX source in the monograph directory | Git blob |
| --- | --- |
| `q_pochhammer_q_binomial_monograph.tex` | `f7cfbdc31b01c3dcab76c3647235e2075b04ddca` |
| `chapters/10_theta_modularity_and_squares.tex` | `eb05b0a36a658692c0c0ed71b41ca4905cb9f267` |
| `chapters/11_bailey_andrews_gordon.tex` | `6203a6e6ffa6ced94e0f4d15a67e063b71b212ea` |
| `chapters/12_limits_reciprocity_and_frontiers.tex` | `551617cf795bc28268dde65a6d1e6050a519c3eb` |

The last unit records the related open problems. References in the paper distinguish prior finite identities from the determinant results. The claims have not been independently refereed or verified in a proof assistant.
