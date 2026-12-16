# Additional primary-source comparison

Date: 28 November 2026. This note compares the actual theorem statements in two full primary PDFs with the manuscript's fixed-field, fixed-degree, fixed-offset **complete coefficient-kernel** theorem. The theorem numbers below refer to the specified arXiv versions.

## Abbe–Shpilka–Wigderson

Emmanuel Abbe, Amir Shpilka and Avi Wigderson, *Reed-Muller codes for random erasures and errors*, [arXiv:1411.4590v1](https://arxiv.org/pdf/1411.4590v1) (17 November 2014); published in IEEE Transactions on Information Theory 61 (2015), 5229–5252.

Write \(D=\sum_{j=0}^{r}\binom mj\). This is binary evaluation-rank work and a direct antecedent.

- **Theorem 4.5** proves independence of random evaluation vectors below an explicit threshold. Its proof and **Lemma 4.16** give the sufficient integer-rounded condition \(s<\sum_{j=0}^{r}\binom{m-t}{j}\), with \(t=\lceil\log_2 D+\log_2(1/\varepsilon)\rceil\), and success probability exceeding \(1-\varepsilon\).
- **Theorem 4.17** gives spanning with \(s=\lceil(1+\delta)D\rceil\), subject to \(0<\delta<1/3\) and \(r\le\eta m\), with \(\eta=O(1/\log(1/\delta))\). Its failure bound is \(\exp[-\Omega(\min\{\delta,2^{-r}\}D)]\).
- The introductory versions are **Theorems 1.1 and 1.3**; the associated erasure statements are **Corollaries 5.1 and 5.2**.

**Comparison.** These statements concern full rank, not the distribution of the positioned kernel. They do not give the nondegenerate fixed-offset law. However, describing them as applying *only* at a fixed proportional gap would understate their scope: the quantitative oversampling theorem allows shrinking \(\delta\) subject to its degree condition. At fixed degree it already covers growing additive surpluses. The new claim should emphasize the exact bounded-offset distribution and complete-subspace comparison.

## Beame–Oveis Gharan–Yang

Paul Beame, Shayan Oveis Gharan and Xin Yang, *On the Bias of Reed-Muller Codes over Odd Prime Fields*, [arXiv:1806.06973v1](https://arxiv.org/pdf/1806.06973v1) (18 June 2018).

Let \(D=|\mathcal M_p(d,n)|\).

- **Theorem 1.1**: for fixed \(0<\delta<1/2\), suitable positive \(c_1,c_2\), every odd prime \(p\), \(d\le\delta n\), and \(j\ne0\),
  \[
  \Pr_f\bigl(|\operatorname{bias}_j(f)|>p^{-c_1n/d}\bigr)
  \le p^{-c_2D}.
  \]
- **Lemma 1.4** bounds evaluation rank from below by \(|\mathcal M_p(d,r)|\) for every set of \(p^r\) points. **Theorem 1.5** identifies the minimum rank among sets of each size through lexicographic initial sets.
- **Lemma 2.4**, with \(d=\lfloor\delta n\rfloor\), bounds the probability that \(t>\eta D\) random evaluations have rank at most \(\gamma D\), for constants \(\eta>1\), \(\gamma>0\).

**Comparison.** The bias theorem controls a much smaller bias threshold, but its exceptional *cardinality* bound is \(p^{(1-c_2)D}\). It does not state the \(p^{o(D)}\) count at polynomially small threshold used in this manuscript. The rank statements are extremal or constant-fraction lower bounds, not a fixed-offset nullity law or complete-kernel comparison. This is a difference of parameter regimes and conclusions, not a claim that the new bias argument uniformly improves their theorem. Their odd-prime setting also differs from the manuscript's arbitrary fixed prime powers.

## Audit conclusion and limits

Neither inspected paper states the manuscript's theorem: for every fixed finite field and degree, and uniformly over coefficient spaces of dimension at least \(\delta m^d\), the whole positioned kernel at \(N=D+u\) has vanishing total-variation distance from the uniform-matrix kernel. Their results are substantial antecedents and should be cited explicitly. The comparison supports describing the proposed contribution as a finer critical-offset and complete-kernel extension; it does **not** support calling random Reed-Muller rank analysis or biased-polynomial counting new topics.

No matching theorem was identified in these two papers. This is a bounded comparison, not a priority certificate, and does not rule out related results elsewhere or consequences obtainable from earlier methods with additional arguments. The manuscript does not replace their growing-degree results, furnish a new decoding algorithm, or supply sharp finite-parameter estimates throughout their regimes.
