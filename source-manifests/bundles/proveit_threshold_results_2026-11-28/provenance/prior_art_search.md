# Focused prior-art search: two proposed results

Search date: November 28, 2026 (America/Los_Angeles). This is a scoped public-web search, not a certification of novelty or a comprehensive MathSciNet/zbMATH review. The comparisons below distinguish statements actually inspected from leads visible only through an abstract. The repository itself was fixed at commit `22cb158b557d0da140ca73059e58aeb3e887f832`.

## Statements searched

1. For uniform `Q` in the bilinear isometry group `{Q in GL(n,F_2): Q^T Q=I}`, count complementary pairs `{S,S^c}` whose principal submatrix has nullity at least `r`. Along `n=r^2+t`, the proposed limit is Poisson with mean `2^(t-1)/gamma`, where `gamma=prod_{j>=1}(1-2^(-j))`.
2. Uniqueness of finite measures from Fourier values at logarithms of primes in a reduced arithmetic progression, under the moment weight `exp(pi|u|/2-C|u|/log^k(e+|u|))`: uniqueness for `k>1`, nonuniqueness for every `C>0` when `k<=1`. A later refinement in the companion draft studies the second-log discount `C|u|/(log|u| loglog|u|)` with constants below/above `pi/2`.

## Assessment

No exact prior statement, and no verified general theorem directly subsuming either exact statement, was located in this search. This negative search finding does **not** establish global priority. The matrix result has a particularly clear external connection: an unanswered public question asks for the typical maximum principal nullity of the identical binary bilinear-orthogonal ensemble. The analytic result lies near a large classical literature on weighted exponential completeness, zero sets with nonradial growth, and logarithmic quasianalyticity; that literature makes a strong novelty claim especially premature without specialist review.

### Matrix result: inspected primary sources and comparisons

- **Vaas, “Principal submatrices of random binary orthogonal matrices,” Mathematics Stack Exchange, 14 January 2026.** https://math.stackexchange.com/questions/5119604/principal-submatrices-of-random-binary-orthogonal-matrices
  - The live page was opened. It defines exactly `O_m={Q:Q^TQ=I}` over `F_2`, and asks for the typical order of `max_J dim ker Q[J]`, including whether linear nullity can occur with overwhelmingly high probability. No answer is displayed on the page at the search date.
  - This is a primary problem statement, not a peer-reviewed survey or proof that the problem is absent elsewhere. The proposed critical Poisson theorem answers a finer question than the one asked there. The leading `sqrt(n)` result was already in the pinned repository and should not be presented as newly proved in this deliverable.

- **Lasha Ephremidze and Ilya Spitkovsky, “Random Generator of Orthogonal Matrices in Finite Fields,” arXiv:2305.08167 (2023).** https://arxiv.org/abs/2305.08167
  - Author-submitted abstract inspected. It provides algorithms for constructing orthogonal matrices over finite fields, including structured matrices and complete lists at small group orders.
  - It is relevant to construction/sampling, but the inspected statement is not a distributional theorem for all principal-submatrix nullities. No exact critical-window law was found in the retrieved material.

- **Takeaki Kariya and C. F. J. Wu, “On the nonsingularity of principal submatrices of a random orthogonal matrix,” Journal of Statistical Planning and Inference 12 (1985), 353–357.** https://www.sciencedirect.com/science/article/pii/0378375885900837 ; DOI: https://doi.org/10.1016/0378-3758(85)90083-7
  - Publisher abstract inspected. This is about an orthogonal eigenvector matrix in a nonnegative-definite random-matrix decomposition and almost-sure nonsingularity under assumptions on the distribution.
  - The title is a close lexical match, but the real-valued statistical setting differs from uniform binary isometries and their large-nullity extremes.

- **Jing Hao, Han Huang, Galyna Livshyts, and Konstantin Tikhomirov, “Distribution of the minimal distance of random linear codes,” arXiv:1912.12833 (2019; revised 2020); published as “Distribution of the Minimum Distance of Random Linear Codes,” IEEE Transactions on Information Theory 68 (2022), 6388–6401.** https://arxiv.org/abs/1912.12833 ; https://par.nsf.gov/servlets/purl/10212183 ; DOI: https://doi.org/10.1109/TIT.2022.3170341
  - Author-submitted abstract and NSF-hosted paper summary inspected. The minimum weight of a uniform random linear code is approximated by the minimum of independent binomial variables, with an integer-scale Gumbel limit.
  - This is substantive adjacent extreme-value prior art. It is about codeword Hamming weights in the uniform linear-code ensemble, not dimensions of subcodes supported on matched erasure sets in the systematic self-dual ensemble induced by binary orthogonal `Q`. It does not directly imply the proposed theorem.

- **Oscar Dahlsten and Martin B. Plenio, “Exact entanglement probability distribution of bi-partite randomised stabilizer states,” arXiv:quant-ph/0511119; Quantum Information and Computation 6 (2006), 527.** https://arxiv.org/abs/quant-ph/0511119
  - Author-submitted abstract inspected. It determines the distribution and concentration of entanglement across a fixed bipartition of a random stabilizer state.
  - This is adjacent to the quantum corollary, but uses the full stabilizer ensemble and a fixed cut. It is not a simultaneous rare-event law over the exponentially many matched cuts in our more restricted ensemble.

- **Graeme Smith and Debbie Leung, “Typical entanglement of stabilizer states,” arXiv:quant-ph/0510232; Physical Review A 74 (2006), 062314.** https://arxiv.org/abs/quant-ph/0510232 ; https://doi.org/10.1103/PhysRevA.74.062314
  - Author-submitted abstract inspected. Establishes near-maximal typical bipartite entanglement and a concentration inequality on the Clifford group.
  - The concentration result is relevant context but is not the critical extreme-value limit in the proposed theorem.

### Analytic result: inspected primary sources and comparisons

- **Andriy Bondarenko, Danylo Radchenko, and Kristian Seip, “Fourier Interpolation with Zeros of Zeta and L-Functions,” Constructive Approximation 57 (2023), 405–461; published online 10 November 2022.** https://link.springer.com/article/10.1007/s00365-022-09599-w
  - Full publisher HTML was opened; Theorem 1.1 and Corollary 1.1 were inspected. Their interpolation uses function/derivative values at zeta zeros together with Fourier values at `log(n)/(4 pi)` for **all positive integers**, for even functions analytic in a strip with integrability assumptions.
  - It is a genuine nearby arithmetic Fourier-uniqueness theorem. It is a two-sequence interpolation statement, unlike uniqueness from just prime-log Fourier samples with the precise almost-critical exponential moment. The retrieved statements do not directly subsume our theorem. The exact sets and transform normalization must not be conflated.

- **Alexander Borichev, Leonid B. Golinskii, and Stanislas Kupin, “On zeros of analytic functions satisfying non-radial growth conditions,” Revista Matemática Iberoamericana 34 (2018), 1153–1176.** https://ems.press/journals/rmi/articles/15693 ; arXiv: https://arxiv.org/abs/1603.04104 ; DOI: https://doi.org/10.4171/RMI/1020
  - Publisher abstract and the first author's publication page were inspected. It gives refined Blaschke-type necessary conditions for zeros of analytic functions on the disk and a cut plane with nonradial growth restrictions.
  - This is an important general-theory lead. The abstract alone does not establish that its precise hypotheses imply the prime-log threshold or the second-log constant. No such deduction was verified. Treat as a lead for further specialist review, not as a proved overlap or a proved absence of overlap.

- **B. V. Vinnitskii and A. V. Shapovalovskii, “A Remark on the Completeness of Systems of Exponentials with Weight in L2(R),” Ukrainian Mathematical Journal 52 (2000), 1002–1009.** https://link.springer.com/article/10.1023/A:1005265314007
  - Publisher abstract and references inspected; full text was not available in the retrieved preview. It asserts new weighted-exponential completeness criteria, extending earlier work by the authors.
  - The abstract is too general to decide equivalence. It is an unresolved prior-art lead. Its cited paper “On the completeness of systems of exponentials with weight,” Ukrainian Mathematical Journal 41 (1989), 1695–1700, and Malliavin's 1955 extrapolation paper may deserve a full literature check.

- **B. V. Vynnyts’kyi, “On zeros of functions analytic in a half plane and completeness of systems of exponents,” Ukrainian Mathematical Journal 46, no. 5 (1994).** https://umj.imath.kiev.ua/index.php/umj/article/view/5712
  - Journal abstract inspected. It discusses half-plane zero sequences under exponential-type bounds and completeness in a semistrip. The PDF viewer did not provide a readable full text in this retrieval.
  - The Fourier-transform composition before our deformation has an angular growth condition, not a supplied global exponential-type bound. A direct application was not established. This remains a general-theory lead.

- **Elias Zikkos, “Closure of the linear span of an exponential system in a weighted Banach space,” Journal of Classical Analysis 10 (2017), 131–146.** https://files.ele-math.com/articles/jca-10-13.pdf ; DOI: https://doi.org/10.7153/jca-10-13
  - Full publisher PDF introduction and Theorem 1.1 inspected. Its hypotheses include frequencies in a sector of angle less than `pi/4`, lacunarity `|lambda_(n+1)|/|lambda_n|>kappa>1`, and growth restrictions on multiplicities. The functions are `x^k exp(lambda_n x)`.
  - These frequencies and hypotheses do not include the oscillatory frequencies `i log p` in the direct weighted-duality formulation of our problem. Its references point to broader weighted-completeness work, but this theorem itself does not subsume the candidate.

- **G. T. Deng, “Incompleteness and closure of a linear span of exponential system in a weighted Banach space,” Journal of Approximation Theory 125 (2003), 1–9.** https://www.sciencedirect.com/science/article/pii/S0021904503001588/pdf ; DOI: https://doi.org/10.1016/j.jat.2003.09.004
  - Publisher-retrieved first page inspected. The introductory assumption on the logarithmic weight is `alpha(t)/|t| -> infinity`.
  - The candidate's logarithmic moment weight tends to the finite slope `pi/2`, so that stated regime does not directly cover it.

- **B. N. Khabibullin, “Distributions of zeros and masses of entire and subharmonic functions with restrictions on their growth along the strip,” Izvestiya: Mathematics 88 (2024), 133–193.** https://doi.org/10.4213/im9335e
  - Publisher-hosted abstract/introduction inspected. It extends Malliavin–Rubel type results for entire functions of exponential type with prescribed zeros and growth along the imaginary axis.
  - This is adjacent zero-set theory. The candidate transforms are strip-analytic, and the exponentiated-variable functions need not extend to entire functions of exponential type. No direct deduction was verified.

## Search log (representative exact query strings)

Both available public search engines were used. Queries included the following; spelling variants and quotation changes were used to avoid relying on one exact phrase.

### Matrix / code / entanglement queries

1. `"random" "binary orthogonal" "nullity"`
2. `"principal submatrices" "Poisson" nullity`
3. `"orthogonal matrices" "principal" "finite fields" nullity`
4. `"Principal submatrices of random binary orthogonal matrices"`
5. `"random binary orthogonal" Poisson nullity`
6. `"random self-dual" "Poisson" code`
7. `"principal" "nullity" "Poisson" finite field`
8. `random stabilizer states maximum entanglement all bipartitions Poisson finite field`
9. `random self dual code generalized Hamming weights Poisson distribution`
10. `"random orthogonal" "binary" "nullity" -site:math.stackexchange.com -site:reddit.com`
11. `"principal submatrices" "finite field" "maximum" nullity`
12. `"random" "orthogonal matrices" "finite fields" "submatrices"`
13. `"principal submatrices" "nullity" random binary -site:math.stackexchange.com`
14. `"maximum nullity" "random" "principal"`
15. `"random" "interlace polynomial" degree`
16. `"generalized Hamming weights" "random" "distribution"`
17. `"nullity" "orthogonal" "random" "finite" distribution Fulman`
18. `"random linear codes" "Poisson" distribution minimum distance Hao Huang Livshyts Tikhomirov`
19. `"Entanglement probability distribution of bi-partite" arxiv`

### Analytic queries

1. `"log primes" "Fourier" uniqueness strip`
2. `"prime" "Fourier transform" "uniqueness" "strip"`
3. `"log primes" uniqueness Fourier transform weight`
4. `"zeros" "strip" "log log" "Blaschke" theorem`
5. `"Muntz" "primes" "weighted" completeness exponential`
6. `Fourier uniqueness primes logarithms exponential weight strip Blaschke`
7. `zero sets analytic strip rapidly growing functions log log Levinson`
8. `"Fourier Interpolation with Zeros of Zeta"`
9. `analytic strip weighted Fourier uniqueness exponentially dense sampling sequence`
10. `"zeros" "strip" "logarithmic integral" functions`
11. `"Muntz" "logarithms" "primes"`
12. `"Müntz" "weighted" "real line" exponential functions`
13. `"A Remark on the Completeness of Systems of Exponentials with Weight"`
14. `"zeros" "functions" "strip" "weight" Sedletskii`
15. `"exponentials" "weight" "Blaschke" completeness strip`
16. `"canonical product" "primes" "zeros" entire`
17. `"Fourier" "log p" "uniqueness" primes -site:academia.edu -site:scribd.com -site:medium.com`
18. `"completeness" "exponentials" "strip" "weight" Vinnitskii Shapovalovskii`
19. `"prime" "sampling" "loglog" Fourier uniqueness`
20. `"strip" "zeros" "loglog" "uniqueness" Fourier`
21. `"weighted" "exponentials" "e^{i" "completeness" strip`
22. `"Fourier" "uniqueness" "exponential weight" "strip"`
23. `"zero sets" "strip" "growth" analytic functions Korenblum`
24. `"zeros" "strip" "majorant" "log" analytic functions Borichev`
25. `"weighted" "exponential system" "exponential weight" completeness real line`
26. `"zero sets" "strip" "double exponential"`
