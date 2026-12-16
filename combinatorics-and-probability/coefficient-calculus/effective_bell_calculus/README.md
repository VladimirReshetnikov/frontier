# Effective Bell Coefficient Calculus

**Finite Poisson certificates, reciprocal diagonals, and uniform shifted asymptotics**  
Research continuation prepared for Vladimir Reshetnikov, December 14, 2026.

The complete mathematical paper is `effective_bell_calculus.pdf`; its editable source is `effective_bell_calculus.tex`. The proofs are self-contained. The programs provide reproducible arithmetic certificates, finite algebraic checks, and numerical illustrations.

## Main results and scope

- **Finite weighted Bell certificates.** For nonnegative block weights, positive pair weight, and deficit `r <= n/2`, the paper gives an exact independent-Poisson reweighting of the coefficient. An explicit pair kernel yields `max(0, Lambda - delta) <= log R <= Lambda` and total variation at most `1 - exp(-delta)`. These bounds require no convergence of the formal generating series and no smallness assumption on `delta`.
- **Truncation and stability.** Retaining finitely many exceptional block sizes gives a computable logarithmic error bound. Additional results control changes in the weights, count means, exponential moments, and relative entropy. Sparse weights extend the range in which the uncorrected exponential coefficient approximation is accurate.
- **Boundary and cubic corrections.** Explicit examples establish sharpness of the pair correction and distinguish coefficient normalization from approximation of the count law. For a fixed analytic weight series satisfying the paper's positivity assumptions, a cubic logarithmic expansion gives a relative asymptotic throughout `r = o(n^(3/4))`.
- **Reciprocal diagonals.** A finite diagonal numerator turns classical inverse-array reciprocity into polynomial coefficient reversal and connects the Stirling, second-order Eulerian, and Narayana examples.
- **Shifted Bell asymptotics.** A specified all-orders Hermite expansion supplies the coefficients, grading, shift regime, and remainder missing from the monograph's withdrawn refined expansion. The paper distinguishes its globally uniform absolute estimate from the relative estimate on the central shift scale.

The paper credits the classical antecedents, including Lagrange inversion, inverse-array reciprocity, Poisson approximations for assemblies, and Bell saddle expansions. It does not claim that those underlying phenomena were first discovered here. The general statements and asymptotic estimates are established by the written proofs; no Lean, Rocq, or other formal proof verification is claimed.

## Contents

| File | Purpose |
| --- | --- |
| `effective_bell_calculus.tex` | Complete paper source, with bibliography included |
| `effective_bell_calculus.pdf` | Compiled paper |
| `verify_certificates.py` | Exact rational checks and the two large Stirling-number certificates |
| `certificate_results.json` | Recorded exact checks and outward-rounded certificate endpoints |
| `verify_diagonals.py` | Exact symbolic checks for diagonal, reciprocity, and cubic formulas |
| `diagonal_verification.json` | Recorded symbolic-check results and software versions |
| `verify_bell_expansion.py` | Exact Hermite-coefficient checks and high-precision Bell residual examples |
| `bell_check_summary.json` | Summary of the Bell checks |
| `bell_numerical_checks.csv` | Numerical Bell residuals for the stated parameter pairs and truncation orders |
| `make_figure.py` | Regenerates the coefficient-comparison data and figure |
| `data.csv` | Included data for the figure |
| `defect_bounds.pdf`, `defect_bounds.png` | Vector and raster versions of the figure |
| `requirements.txt` | Versions of the Python packages used for the supplied outputs |
| `source_record.json` | Reviewed source identity, scope, reference URLs, and attribution record |
| `manifest.json` | Packaged file hashes and verification summary |

Keep `defect_bounds.pdf` beside the main TeX source when compiling. No separate bibliography file, external TeX section files, or network lookup is required.

## Reproduction

Run the following commands from the extracted archive directory. Python 3.12.16 was used for the supplied outputs. A recent Python 3 environment with the packages below is sufficient; the exact rational certificate script itself uses only the standard library.

### Install Python dependencies

```bash
python3 -m pip install -r requirements.txt
```

The requirements pin the tested versions of SymPy, mpmath, and Matplotlib. Installation requires access to those packages unless they are already present; the mathematical computations themselves do not access the network.

### Rebuild the paper

Use a TeX Live or MiKTeX installation with pdfLaTeX, Latin Modern, and the standard packages named in the preamble:

```bash
latexmk -pdf -interaction=nonstopmode -halt-on-error effective_bell_calculus.tex
```

If `latexmk` is unavailable, run this command three times to settle references and the table of contents:

```bash
pdflatex -interaction=nonstopmode -halt-on-error effective_bell_calculus.tex
```

The source uses ordinary packages including `geometry`, `microtype`, `amsmath`, `amssymb`, `amsthm`, `mathtools`, `bm`, `booktabs`, `longtable`, `tabularx`, `xcolor`, `graphicx`, `xurl`, `fancyhdr`, `enumitem`, `hyperref`, and `cleveref`.

### Run the three verification programs

```bash
python3 verify_certificates.py --benchmark --output certificate_results.json
python3 verify_diagonals.py --max-defect 5 --output diagonal_verification.json
python3 verify_bell_expansion.py
```

The first command runs the finite checks and recreates both large-number benchmarks. Omitting `--benchmark` runs only its finite checks. The second program accepts `--max-defect` from 1 through 8; the delivered receipt uses 5. The third program writes its JSON summary and CSV beside the script and uses 70 decimal digits for the numerical examples.

The recorded run contains 84 exact core identities, 285 kernel checks, and 28 logarithmic-bound checks; 71 exact diagonal/cubic identities; and 21 exact Hermite/Bell symbolic assertions plus an initial Bell-number-vector check. The Bell CSV contains 75 numerical residuals, from 15 parameter pairs and five truncation orders.

### Redraw or recompute the figure

To redraw the included data:

```bash
python3 make_figure.py --plot-only
```

To recompute the exact integer coefficients and then regenerate the data and both figure formats:

```bash
python3 make_figure.py --n 10000 --max-defect 400 --step 5 --digits 60
```

These are the script's defaults. Its constraints are `n >= 2*max-defect`, `step >= 2`, and `digits >= 40`. An optional `--output-directory PATH` selects a different output directory. With `--plot-only`, that directory must already contain `data.csv`.

## What the computations establish

**Exact rational certificates.** `verify_certificates.py` uses integer and `Fraction` arithmetic. For the two large benchmarks, logarithms, exponentials, pi, and factorial logarithms are enclosed using finite rational formulas with explicit remainder bounds; decimal endpoints are rounded outward. These are numerical certificates conditional on the mathematical bounds proved in the paper, not floating-point estimates of the endpoints.

**Finite exact algebra.** The SymPy checks compare polynomial or rational expressions exactly at the reported finite indices. They help detect algebraic and indexing errors; they do not establish all-index identities or uniform asymptotic remainders by themselves.

**Illustrative numerical data.** The figure starts from independently computed exact integer Stirling coefficients, but its logarithms and activity sums are subsequently evaluated numerically at the chosen precision. The Bell examples also use exact Bell integers followed by high-precision numerical evaluation. Neither CSV is an interval-arithmetic certificate. Their purpose is to illustrate the proved estimates and correction terms.

Re-running the programs updates the corresponding JSON, CSV, and figure outputs. Numerical formatting and PDF metadata may vary across software versions even when the mathematical results agree.

## Reviewed source and provenance

The starting monograph is **Combinatorial Coefficient Calculus**, in the following repository directory:

<https://github.com/VladimirReshetnikov/ProveIt/tree/main/Analysis/FabiusFunction/docs/semi-formalized-research-frontiers/drafts/combinatorial-coefficient-calculus/Combinatorial_Coefficient_Calculus>

The focused review covers its diagonal, reciprocity, probabilistic, and saddle-point mechanisms. `source_record.json` records this scope and the primary reference URLs; the archive manifest records the delivered files' SHA-256 hashes and check summaries.

The comparison is anchored to the reviewed TeX source, not to an assumed match between a mutable repository branch and an older PDF:

- Source filename: `Combinatorial_Coefficient_Calculus.tex`
- Source size: 608,637 bytes
- Git blob: `a2ea75ba57d2fc7c2e83eedc81d0c03e8ab37890`
- SHA-256: `000936eff3d48836a0e37e57b065dbc4eff2ee80145070ae546d3120ee48a4b0`
- Latest directory commit returned at retrieval: `8369ae3c05e8c5f5cf6e3123f57bcff94264211f`

The paper's introduction, comparison tables, and bibliography explain which monograph statements are strengthened, which classical facts are reformulated, and which incomplete asymptotic claims are completed.
