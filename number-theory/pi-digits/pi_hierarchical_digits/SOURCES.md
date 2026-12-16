# Sources, snapshots, and attribution

Companion to **Beyond digit changes: quantitative separation of π from binary substitution sequences**, dated 13 December 2026. Bibliographic keys below match the manuscript. Repository links are pinned to commits; “current” in the source survey means the particular later snapshot inspected for this task.

## Inspection and verification scope

The investigation read the ProveIt inventories, relevant theorem statements and selected Lean endpoints, the supplied earlier manuscript, and the relevant arguments and qualification statements in the linked papers. The Yu TEX files listed below were retrieved in full; inspection concentrated on the results pertinent to π, digit structure, BBP sums, and their dependencies.

**No independent upstream Lean build, kernel replay, or full transitive dependency audit was performed.** Upstream verification reports remain attributed to their repositories. The exact finite checks distributed with the present paper verify the identities and finite enumerations specified in `CHECKS.md`; they do not constitute a formal verification of its analytic or geometric proofs. ProveIt's catalog itself distinguishes a manuscript containing a proof from a result independently checked by ProveIt. This survey is not an exhaustive priority or novelty certification.

## Immutable repository snapshots

| Repository and role | Commit and source |
| --- | --- |
| **ProveIt**: catalog requested by the user | `734ca6d57353663146439e54b2dacb56b54c7079`; [theorem inventory](https://github.com/VladimirReshetnikov/ProveIt/tree/734ca6d57353663146439e54b2dacb56b54c7079/docs/theorems), [web inventory](https://github.com/VladimirReshetnikov/ProveIt/tree/734ca6d57353663146439e54b2dacb56b54c7079/docs/theorems/web) |
| **OpenAI/math**, family 017: older source pinned by the catalog | `3344da59991ed94f9ba711217b29c1d760badfa6`; [The irrationality exponent of π is 2, 24 September 2026](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-irrationality-exponent-of-pi-is-2-September-24-2026/build), [Main.lean theorem endpoint](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/OAI/NumberTheory/PiExponent/Main.lean) |
| **OpenAI/math**, later source inspected for the Schanuel discussion | `0a7d702ba75db81ba09de7600adeefcd637588c1`; [Schanuel's conjecture, 11 December 2026](https://github.com/openai/math/tree/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Schanuels-conjecture-December-11-2026) |
| **YinkaiYu/pi-ridout-theorem**: original Ridout repository | `cd15c3cb954bcfae74d765b29ef142d2dbb22352`; [repository](https://github.com/YinkaiYu/pi-ridout-theorem/tree/cd15c3cb954bcfae74d765b29ef142d2dbb22352), [paper/main.tex](https://github.com/YinkaiYu/pi-ridout-theorem/blob/cd15c3cb954bcfae74d765b29ef142d2dbb22352/paper/main.tex) |
| **YinkaiYu/math**: later collection containing papers 01–06 | `4775d28dc98cb043aff5f45c5df87b5c3bc66cb9`; [papers](https://github.com/YinkaiYu/math/tree/4775d28dc98cb043aff5f45c5df87b5c3bc66cb9/papers) |

The older OpenAI commit pinned inside ProveIt is distinct from the later OpenAI snapshot. The Yu papers were followed directly to their repositories; their later statements are not inferred from the older catalog. The directly relevant ProveIt entry is [family 017.1](https://github.com/VladimirReshetnikov/ProveIt/blob/734ca6d57353663146439e54b2dacb56b54c7079/docs/theorems/web/openai/number-theory/017-the-irrationality-exponent-of-is-2/017.1-the-irrationality-exponent-of-pi-is-2.md).

## Yu papers and the inspected local copies

Author: **Yin-Kai Yu**. Papers 03–06 are cited by their pinned repository sources, rather than by an unverified arXiv identifier.

| Key | Title and primary link | Local inspection alias |
| --- | --- | --- |
| `Y1` | *The base-b irrationality exponent of π is one*, December 2026; [arXiv:2612.06532](https://arxiv.org/abs/2612.06532); [paper 01](https://github.com/YinkaiYu/math/tree/4775d28dc98cb043aff5f45c5df87b5c3bc66cb9/papers/01-pi-base-b-irrationality-exponent) | No separate downloaded TEX hash listed |
| `Y2` | *Ridout's theorem for π*, December 2026; [arXiv:2612.11441v1](https://arxiv.org/html/2612.11441v1); [paper 02 source](https://github.com/YinkaiYu/math/blob/4775d28dc98cb043aff5f45c5df87b5c3bc66cb9/papers/02-pi-ridout-theorem/paper/main.tex) | `research/yu_ridout.tex` |
| `Y3` | *Separated words have complexity at least 3k*, 2026; [paper 03 source](https://github.com/YinkaiYu/math/blob/4775d28dc98cb043aff5f45c5df87b5c3bc66cb9/papers/03-complexity-repetition-dichotomy/paper/main.tex) | `research/yu_paper03.tex` |
| `Y4` | *Polynomial Weyl sums up to degree o(√log B)*, 2026; [paper 04 source](https://github.com/YinkaiYu/math/blob/4775d28dc98cb043aff5f45c5df87b5c3bc66cb9/papers/04-uniform-vinogradov-multibase/paper/main.tex) | `research/yu_paper04.tex` |
| `Y5` | *Can BBP equidistribution force normality?*, 2026; [paper 05 source](https://github.com/YinkaiYu/math/blob/4775d28dc98cb043aff5f45c5df87b5c3bc66cb9/papers/05-bbp-interpolation-normality-barriers/paper/main.tex) | `research/yu_paper05.tex` |
| `Y6` | *Ergodic optimization and radian Gauss sums on missing-digit Cantor sets*, 2026; [paper 06 source](https://github.com/YinkaiYu/math/blob/4775d28dc98cb043aff5f45c5df87b5c3bc66cb9/papers/06-ergodic-optimization-cantor-gauss/paper/main.tex) | `research/yu_paper06.tex` |

The two pinned Ridout repositories contain the same `main.tex` Git blob, `6d1ba8eeff1c5fdcd417c9c41b66a726d5c2a776`. The most directly used parts of `Y2` are its partial-denominator argument, six finite polynomial certificate families, fifteen-block consequence, and superlogarithmic substitution-distance result. Paper 03's application to π uses the Ridout input; paper 04 averages over bases; papers 05–06 do not establish the intact fixed-base BBP cancellation required for π normality.

The catalog aliases are:

- `research/catalog_readme_0.md`: [docs/theorems/README.md](https://github.com/VladimirReshetnikov/ProveIt/blob/734ca6d57353663146439e54b2dacb56b54c7079/docs/theorems/README.md).
- `research/catalog_readme_1.md`: [docs/theorems/web/README.md](https://github.com/VladimirReshetnikov/ProveIt/blob/734ca6d57353663146439e54b2dacb56b54c7079/docs/theorems/web/README.md).

## Classical and general primary references

- **`BBP`** D. H. Bailey, P. B. Borwein, and S. Plouffe, *On the rapid computation of various polylogarithmic constants*, **Mathematics of Computation 66** (1997), 903–913. [doi:10.1090/S0025-5718-97-00856-9](https://doi.org/10.1090/S0025-5718-97-00856-9).
- **`BC`** D. H. Bailey and R. E. Crandall, *On the random character of fundamental constant expansions*, **Experimental Mathematics 10** (2001), 175–190. [Author-hosted primary paper](https://www.davidhbailey.com/dhbpapers/baicran.pdf).
- **`Lagarias`** J. C. Lagarias, *On the normality of arithmetical constants*, **Experimental Mathematics 10** (2001), 355–368. [arXiv:math/0101055](https://arxiv.org/abs/math/0101055).
- **`KN`** L. Kuipers and H. Niederreiter, *Uniform Distribution of Sequences*, Wiley, 1974.
- **`Mondal`** P. Mondal, *How many zeroes? Counting the number of solutions of systems of polynomials via geometry at infinity*. [arXiv:1806.05346v5](https://arxiv.org/abs/1806.05346v5), especially Corollary VIII.3.
- **`Laz`** R. Lazarsfeld, *Positivity in Algebraic Geometry I*, Springer, 2004. [doi:10.1007/978-3-642-18808-4](https://doi.org/10.1007/978-3-642-18808-4), especially Corollary 1.4.10.
- **`Stacks`** The Stacks Project Authors, *The Stacks Project*: [blowups, 02OS](https://stacks.math.columbia.edu/tag/02OS), [graded pieces, 0AG6](https://stacks.math.columbia.edu/tag/0AG6), [higher direct images, 0AG7](https://stacks.math.columbia.edu/tag/0AG7), [Serre vanishing, 0B5U](https://stacks.math.columbia.edu/tag/0B5U), and [models of curves, 0BXX](https://stacks.math.columbia.edu/tag/0BXX).

## Supplied companion manuscript

**`Prior`** OpenAI ChatGPT, *Digit changes and prediction in the expansions of π: A quantitative logarithmic interpolation argument*, 12 December 2026. Supplied by the user as `pi_digit_changes(1).zip`; its actual TEX/PDF contents were inspected. The earlier quantitative digit-change and prediction bound, and the quantitative geometric interpolation argument reproduced in Appendix A, are attributed to this manuscript. Its TEX and PDF hashes agree with the supplied `SHA256SUMS`.

```text
SHA256                                                            Research-workspace file
6e76354b6643bf942499690c00f07a173cbd8865f5e88331c257a7b7f73c7e3e  upload/pi_digit_changes(1).zip
b2806b928abdd9455100c0764131a2d4fc4bf2cbba1803b2d9faeb4492cbcf4c  prior/pi_digit_changes.tex
91cffff2f4a7a57bd00fedd7b86fe536297e13470a767efd6df5bd27d8796077  prior/pi_digit_changes.pdf
```

## Downloaded text checksums

These SHA256 values identify the actual local text copies inspected. Each of the seven downloaded text files has **one additional terminal LF byte** compared with its pinned upstream Git blob. Removing precisely that final byte reproduces the upstream blob identity; this was checked against the repository metadata for every file. The second block records the SHA256 values of those upstream bytes. No source text was otherwise changed.

The paths are research-workspace aliases; they do not imply that third-party source files are bundled with this deliverable.

**Locally inspected bytes:**

```text
f8a34e8f6db2575143ded65ed34b01351f50fc18727eea21df86ffc722a02d04  research/yu_ridout.tex
3b0fd6175c8a4ffbb440d9663a92d2626069fe6004e610fc55663a63e8c36f1e  research/yu_paper03.tex
ec25a21f7eb373279135e43f69a4ae82443e2f5a47aec4272b4ce2d15a029f7e  research/yu_paper04.tex
ccc51c46a704d6d6a83fd845b958ff453244caf8d8be0a175882462ffc035202  research/yu_paper05.tex
c9bc869d3985997e922f2d794a9bb68506770d2b9086c365a071a1788d2d85fe  research/yu_paper06.tex
adde1059a03399bd9fbb015950436c17548240fe59d3c5372b84fcefea5f3126  research/catalog_readme_0.md
02bfbbee1d2e452c48a44f6e18d9faefc5a5ca83889d7a549e300493dc419641  research/catalog_readme_1.md
```

**Pinned upstream bytes, using the same aliases to identify sources:**

```text
554b57d58a1fd70c6e9481d40f9d3460a361aff7a399453b23d2cdae314848e8  yu_ridout.tex
3bd9e73fa411de4138713f26adb6439d23c9e66e8012ad202251c3e17c342566  yu_paper03.tex
b35122db65eb17d169b56b1ca2421cb5239b825d8dd766ff3114bf55028d3b15  yu_paper04.tex
df6aa509fdeeae7015066811468a99072069e6dbfe28726b070309f7203691b0  yu_paper05.tex
5f81efd8a8d986d04762332ccb6e79c256cd93368adaf7ad32d27dd8df5f068a  yu_paper06.tex
f3a6184b62f9f409e670981a39372908d69e1ec16d5f79539472b6e93928723c  catalog_readme_0.md
f1da7a8c1ab6c00b3ec86c99e3cdbc458741ad6026479978093c5c931bbd97dc  catalog_readme_1.md
```

## Attribution of the present manuscript's additions

The manuscript develops the explicit exceptional-scale cover for a narrow denominator profile, retains the transverse row average in the determinant, and combines the cover with Yu's polynomial certificates to obtain the uniform quantitative distance from hierarchical two-template words, including its moving-interval and simultaneous-multiple versions. It also develops the exact paired-XOR selection consequence, the fourteen-block obstruction for the specifically defined certificate class, and the all-base biased-family separation argument.

The logarithmic interpolation method is attributed to the OpenAI manuscript; the quantitative geometric argument and earlier prediction rate to `Prior`; the finite certificate families and existing superlogarithmic substitution comparison to Yu; and the BBP formula to Bailey–Borwein–Plouffe. These additions are presented with paper proofs and bounded finite checks, without a claim of independently certified novelty. Neither normality nor simple normality of π is claimed.
