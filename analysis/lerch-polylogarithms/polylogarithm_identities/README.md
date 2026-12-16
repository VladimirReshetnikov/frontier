# Three continuations of Polylogarithms and their Arithmetic Bridges

The papers are independent and can be read in any order. The main article is
**Gaussian harmonic sums and the exact Tate denominator**. Links in all
three papers refer to the [manuscript at revision 734ca6d57353](https://github.com/VladimirReshetnikov/ProveIt/tree/734ca6d57353663146439e54b2dacb56b54c7079/Analysis/Polylogarithms/docs/manuscript).

| Paper | Pages | Where to begin |
|---|---:|---|
| gaussian_sums.pdf | 17 | Theorem 1.1 gives the two conjectured Gaussian evaluations. Theorems 2.1 and 3.1 give the sharp pure Tate denominators. Section 7 gives the finite certificate. Section 8 gives additional values. |
| angular_zero_arc.pdf | 9 | Theorem 1.1 gives the full radial interval and strict monotonicity. Section 5 evaluates integrals along the arc. The final page plots the weight-three example. |
| rational_herglotz.pdf | 14 | Theorem 1.1 gives the rational argument test in the five-term calculus. Sections 3–5 give real evaluations. Section 6 treats linear combinations across conductors. |

## Rebuild the articles

Each PDF has a standalone TeX source with the same stem. Run pdfLaTeX twice on each source in a standard TeX Live installation. A third pass is harmless. The bibliographies, formulas and any plotted coordinates are embedded in the sources. No shell escape or external figures are required.

## Replay the arithmetic

Use Python 3.9 or later. Run the commands in this directory.

```sh
python3 verify.py
python3 verify.py --weight 9 --inner 1 --basis odd
python3 verify.py --weight 13 --inner 3 --basis short
```

The first command reproduces checks.txt using standard-library rational arithmetic. For an odd weight w and an inner index b it treats the sum with outer exponent w-b and generalized harmonic numbers of order b. The product index r stands for beta(w-r) times log(2) at r=1, and beta(w-r) times zeta(r) otherwise. The formula for the final signed integer is (7.1). The script tests the matrix and interval calculations. The comparison, coaction and tail theorems are proved in the article.

The following independent diagnostics use mpmath. Their recorded outputs are radial-checks.txt and symbols-checks.txt. Small numerical residuals are checks of conventions and implementations. The companion papers give analytic proofs.

```sh
python3 radial_check.py
python3 radial_check.py --coordinates
python3 check_symbols.py
```

The angular script takes the principal complex branches used in the paper. Its second command also prints plot coordinates. The Herglotz script compares the two lists of coprime pairs by exact integer tests, and evaluates integral and series identities numerically.

## Scope

The papers develop the selected manuscript questions. They make no universal claim of priority. The motivic basis claims and the formal five-term obstructions carry the qualifications in the articles. None requires numerical period independence. This is ordinary mathematical work with reproducible computations, without proof-assistant formalization.
