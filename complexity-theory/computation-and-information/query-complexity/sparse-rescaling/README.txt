SPARSE RESCALING REPAIRS POLYNOMIAL RECOVERY UNDER SYMMETRIC NOISE

paper.tex and paper.pdf contain the complete 16-page mathematical argument.
Theorems 1.1-1.3 give the exact information quotient, its optimal sample law,
and sparse rescaling repair for any fixed nonuniform additive noise law.
Theorems 2.1-2.3 give the cubic F4 specialization, the sharp second repair
scale at optimal total cost, and the exact finite zero-error design.

CENTRAL CUBIC RESULT

Write F4 = F2[omega]/(omega^2+omega+1). An ordinary measurement is f(x)+Z;
an altered measurement is omega*f(x)+Z. The multiplier acts before noise.
For cubics in n variables, B = 2*binomial(n+3,3) is the coefficient-bit count
and w = (n+1)^2 is the exact number of bits invisible to ordinary probes.
For noise masses (1-p)/2,(1-p)/2,p/2,p/2, with fixed 0<p<1/2, put
c=1-h2(p), v=p(1-p)[log2((1-p)/p)]^2, and z=Phi^{-1}(1-epsilon).
The optimal total count is

  m = B/c + sqrt(B*v/c^3)*z - log2(B)/(2*c) + O(1).

Keeping this total optimum to O(1), the necessary and sufficient second
scale of the altered-probe budget is

  r = w/c + (1+o(1))*sqrt((w*v/c^3)*ln(m)).

The converse permits adaptive points, adaptive nonzero multipliers, and
randomization, with deterministic total length and a pathwise cap on r.
The upper bound uses deterministic designs with fixed multiplier omega.
This is a second-scale ratio theorem for r, not an O(1) remainder for r.

When Z is uniform on F2, exactly B total and w altered probes recover every
cubic with zero error. Both numbers are minimal. The included algorithm
constructs a design and decodes in polynomial time by binary elimination.

REPRODUCTION

Requires Python 3.10+; no third-party Python packages are used.
From this directory, run:

  make checks

or run these four commands individually:

  python3 code/verify_f4_ambiguity.py
  python3 code/verify_optimal_design.py --max-n 10
  python3 code/verify_likelihood.py
  python3 code/verify_joint_converse.py

The evidence JSON files record actual completed checks:
- 25 exhaustive evaluation-rank/orbit comparisons and 4 explicit basis checks;
- optimal designs for n=1,...,10, with all 2,000 coefficient basis messages
  reconstructed exactly;
- 10,240 likelihood identities, 2,544 exact overlap comparisons, and 12 finite
  Bayesian experiments;
- 72 joint-converse threshold pairs and 1,088 message-specific adaptive
  noise-queue distributions, using exact rational arithmetic.

evidence/optimal_f4_cubic_n3_design.json supplies all 40 queries and the
inverse decoding matrix for n=3: 24 ordinary and 16 altered probes.

To rebuild the PDF in a standard TeX installation, run `make paper.pdf`.
Required packages include Latin Modern, AMS packages, mathtools, microtype,
enumitem, booktabs, hyperref, cleveref, fancyhdr, and latexmk.

STATUS AND SCOPE

The exact finite checks supplement the proofs; they do not verify an
asymptotic theorem by exhaustive enumeration. The noisy asymptotic designs
use maximum-likelihood decoding; no efficient noisy decoder is asserted.
The polynomial-time decoder claim concerns the uniform-F2-noise endpoint.
Neither RH nor GRH is used. The subfield-code and Hermitian algebra, inverse
rank theorem, and coding normal approximation are credited in the paper.
The final audit is an independent assistant review, not external peer review.
No Lean formalization, worldwide priority, or field-wide breakthrough status
is certified. The proof and its source relationships are supplied for review.
