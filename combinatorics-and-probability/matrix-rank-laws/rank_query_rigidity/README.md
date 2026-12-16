# What k queries determine about a random matrix

Research note prepared for Vladimir Reshetnikov, 28 November 2026.

The complete mathematical deliverable is paper.pdf, with editable source
paper.tex. It proves an exact extremal theorem inspired by the kernel-counting
step in the finite-field positive-type part of the ProveIt GRH development.
The new statements are unconditional: they do not assume RH or GRH.

## Main result

A random b-by-a matrix over the finite field F_q is k-good when its images on
every k independent input vectors are jointly uniform. For b >= a > k >= 1,
all possible nullity distributions of these matrices form an explicit
(a-k)-dimensional simplex. Its exact total variation diameter is

    [a choose k]_q * q^(-b*k) * D(q,k,a).

The paper gives a closed finite product/sum for D, all simplex vertices, and
attaining ensembles. In the square case these are the classical linearized
polynomial families

    L0(x) = A0*x + A1*x^q + ... + A(k-1)*x^(q^(k-1)),
    L1(x) = x^(q^k) + L0(x),

with independent uniform coefficients in F_(q^n). Their transcripts agree
under every classical algorithm using at most k adaptive evaluations. Their
rank distributions attain the largest possible separation among k-good
ensembles. Exactly k+1 independent queries distinguish this pair perfectly.

The algebraic families, the notion of k-goodness, and Gaussian-binomial
inversion are established prior work. The proposed contribution is the exact
rank-law simplex, its finite diameter, and the sharp finite-moment comparison
that proves it. The targeted literature review is not a guarantee of worldwide
priority; see notes/novelty.md and Section 2 of the paper.

## Exact example

Over F16 = F2[t]/(t^4+t+1), set k=2. Each family has 256 maps.

| Nullity | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| L0(x) = ax + bx^2 | 30 | 225 | 0 | 0 | 1 |
| L1(x) = x^4 + ax + bx^2 | 86 | 135 | 35 | 0 | 0 |

The exact rank-law distance is 91/256. Every one of the 210 ordered
independent two-input experiments is uniform in each ensemble. The verifier
also checks an adaptive experiment against all 65,536 binary 4-by-4 matrices,
and recovers the leading coefficient perfectly with three queries.

## Files

- paper.tex and paper.pdf: full statements, proofs, examples, and references.
- code/verify_moments.py: exact rational checks of the moment identities,
  signed-curve diameter, positivity, sharpness, and stability inequality.
- code/verify_f16.py: exhaustive finite-field enumeration and query checks.
- code/make_figures.py: reproducible figures and exact diameter table.
- data/moment_checks.json and data/f16_checks.json: verifier outputs.
- data/diameters.csv: exact rational and decimal diameter data.
- data/diameter_table.tex: generated table included in the paper.
- figures/: publication figures in PDF and PNG formats.
- notes/source_map.json: pinned source URLs and checksums.
- notes/novelty.md: connection to predecessors and limits of the priority claim.
- notes/formalization.md: a proposed Lean integration plan.
- data/build_validation.json: recorded compilation and rendering checks.
- MANIFEST.sha256: checksums of the deliverable files.

## Reproduce the checks

The two verifiers require Python 3 and only the standard library. Run them
from the archive's top-level directory:

    python3 code/verify_moments.py > data/moment_checks.json
    python3 code/verify_f16.py > data/f16_checks.json

They use exact integers and fractions, not floating-point acceptance tests.
Successful completion and a status field in each JSON file indicate success;
any failed mathematical check raises an assertion. Run Python normally,
without its assertion-disabling optimization flag.

The finite grid checks supplement the general proofs. They are not a
substitute for those proofs.

## Rebuild the figures and PDF

Figure generation requires matplotlib. The document uses standard LaTeX
packages, including amsmath, amsthm, mathtools, lmodern, microtype, booktabs,
geometry, fancyhdr, aliascnt, hyperref, and cleveref. A complete TeX Live installation
with latexmk is sufficient.

    python3 code/make_figures.py
    latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex

Alternatively, run make to execute both verifiers, regenerate the figures,
and compile the paper. A configured Tectonic installation can also compile
paper.tex after generating the figures.

The exact verifier outputs do not depend on matplotlib or TeX. Decimal CSV
columns and plotted positions are rounded for display; the corresponding
exact fractions are included.

## Scope and formal status

The theorem describes the rank-distribution projection, not the full
polytope of k-good matrix laws. Its diameter is pairwise ambiguity, not an
asserted minimax estimator radius. Exact moment information is not the same
as observing a small number of samples.

No new Lean formalization or fresh build of the GRH project is included.
The deliverable is a complete mathematical proof with reproducible exact
checks. The source connection is pinned to commit
06f515036a46eec66ed1302fd297899c1359391e of VladimirReshetnikov/ProveIt.
