# Mixed Support Budgets and Stronger Finite Certificates for Tetrahedral Enclosures

Research paper prepared for Vladimir Reshetnikov, 11 December 2026.

## Result

For a three-dimensional convex body K, let m(K) be the minimum volume of a
containing tetrahedron, and let v_* = sup_K m(K)/|K|. The paper proves

```text
9/2 <= v_* <= (36450000/82121)^(1/3)
            = 7.6280658676681990701222764171081301249079055125...
            < 7.628066.
```

The strongest of the three actual attachments is the cubic-amplification
report, with upper endpoint

```text
7.6299948538743685354926717498830465508512243885...
```

The new upper endpoint decreases by

```text
0.0019289862061694653703953327749164259433188759...
```

The interval width above 9/2 decreases by approximately 0.0616290536%.
This is a strict, modest improvement; the exact optimal constant is not
determined by these arguments.

The principal deliverables are the complete paper in PDF and its TeX source.
The two additional TeX inputs and vector figure PDFs are included so the
paper can be rebuilt without regenerating any proof data.

## New mathematical ingredients

1. **Mixed support budgets.** Mixing the grouped area measure of an excursion
   hull with the original inscribed tetrahedron retains the smaller support
   budget L=1+D. For complementary excursions b,c and x,y>=0, x+y<=1,

   ```text
   27(1+xb)(1+yc) <= [(1-x-y)L+(x+y)r]^3.
   ```

2. **Coupled reflected transfer.** The one-excursion specialization yields an
   original-depth-dependent cap. The proof keeps that dependence until after
   contraction and proves the contracted expression decreases over the whole
   admissible depth range. It does not incorrectly substitute the lower depth
   endpoint into an increasing uncontracted cap.

3. **Direct cap rectangles and original row depths.** Two rational tests exclude
   the holes between the five finite rectangles. The stronger row transfer
   retains the original depth and gives

   ```text
   (1+a_i)N_ij <= [1+lambda(theta-1)](1+2lambda)/3.
   ```

4. **Piecewise affine pair estimates.** Two affine pair-product bounds, with
   slopes 6 and 9, are certified on their active subintervals. Subdivision at
   their crossing restores separate affinity on every deficit box. The full
   cubic row expansion is retained.

5. **A new complete finite theorem.** The unchanged enriched C++ source from the
   strongest attachment is executed on all 125 root cases at the new tuple
   `821 500 16940 8192 16940`.

The analytic depth threshold 2.06864 is smaller than the old 2.0689 because
it is proved under a stronger target contradiction. The improvement comes
from the compatible combined parameters, not from comparing depth numbers
in isolation.

## Exact constants

```text
theta       = 82121/50000       = 1.64242
Gamma       = 12929/6250        = 2.06864
e           = 429/6250
beta        = 51/20
E           = 7/100
ell         = 5/8
u           = 8/5
mixing t    = 37/40
finite theta0 = 821/500         = 1.642
finite D0     = 4235/2048       = 2.06787109375
kappa       = 1890625/1891328
R           = 1769780208273/500000000000
G           = 106313870089/50000000000
R0          = 35393/10000
Rhat0       = 1855613/524288
tau0        = 6389431511359831397/3891110078048108544
C0          = 471429/1000000
```

The five finite cap rectangles, with denominator 10^6, are

```text
(642000,514089), (514089,642000),
(602450,562722), (562722,602450), (562900,562900).
```

The main direct rectangle tests use the simple weights 1/2 and 643/1000.
Their margins are greater than 7068/10^9 and 9239/10^10 respectively.

## Verification coverage

| Component | Exact coverage |
| --- | ---: |
| Supporting-depth profiles | 63 |
| Rational diagonal duals | 126 |
| Row-envelope intervals | 393 |
| Restricted pair intervals | 410 |
| Continuous polynomial cells | 803 |
| Recorded Bernstein coefficients | 25,868 |
| Independently reconstructed coefficients | 26,654 |
| Deficit boxes | 516 |
| Distinct amplification grid vertices | 3,385 |
| Complete finite roots | 125 |
| Unresolved finite cases | 0 |
| Full finite nodes | 20,295,723 |
| Maximum finite subdivision depth | 35 |

The smallest grid margin is exactly

```text
46327074244468353599433209841247711
/
76293945312500000000000000000000000000
```

which is approximately 0.0006072182275370956043. The smallest rational
convex-dual margin exceeds 7e-7. The independent analytic reconstruction
imports no primary proof-formula module. Its 786 additional coefficients
come from degree elevation, two per row-envelope cell.

The complete finite execution totals are recorded in
`verification/finite_records_audit.json` and in the paper. The full records
and original execution manifest are under `finite/records/`.

## One-command exact replay

Run from the extracted package directory:

```sh
python3 code/verify_all.py
```

Only Python 3 and its standard library are needed. Keep assertions enabled;
do not use `python -O`. This command:

- regenerates the complete analytic certificates;
- independently reconstructs every analytic proof component;
- checks the scalar transfer in two implementations;
- runs both native-arithmetic audits;
- audits all 125 complete finite records and their source identity.

The resulting receipt is `verification/replay/summary.json`. This short
replay audits the completed finite search; it does not execute a new
native finite traversal.

## Repeat the complete finite computation

A C++17 compiler supporting signed 128-bit integers, such as GCC, is required.
The output directory must be new or empty. Keep C++ assertions enabled.

```sh
python3 finite/run_finite.py \
  --source finite/verify_contacts.cpp \
  --output verification/fresh_finite --workers 7 \
  --parameters 821 500 16940 8192 16940

python3 finite/audit_records.py verification/fresh_finite \
  --source finite/verify_contacts.cpp \
  --parameters 821 500 16940 8192 16940 \
  --output verification/fresh_finite_audit.json
```

Worker count changes scheduling only. The runner executes each root in its
own process because the source's node limit is cumulative within one process.
A missing root, nonzero exit, failed assertion, resource limit, unresolved
cell, or unfinished manifest is a failure.

The source SHA-256 is

```text
5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c
```

It is byte-for-byte identical to the enriched source in the attached
cubic-amplification archive. Reproduction-wrapper defaults select the new
parameter tuple; the mathematical C++ engine is unchanged.

## Rebuild the paper

The vector figures and exact table inputs are already included:

```sh
tectonic -X compile --keep-logs tetrahedral_mixed_budgets.tex
```

or, with a complete standard LaTeX installation,

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error \
  tetrahedral_mixed_budgets.tex
```

Optional explanatory figure regeneration requires NumPy and Matplotlib:

```sh
python3 code/make_figures.py
```

Figures, timings, and printed floating-point numbers are not proof inputs.
The final decimal endpoint is enclosed by exact integer cube comparisons.

## Main files

| Path | Purpose |
| --- | --- |
| `tetrahedral_mixed_budgets.pdf` | Complete research paper |
| `tetrahedral_mixed_budgets.tex` | Main TeX source |
| `analytic_table.tex`, `certificate_constants.tex` | Exact table and count inputs |
| `code/parameters.json` | Frozen rational analytic data |
| `code/verify_piecewise.py` | Deterministic primary analytic checker |
| `code/audit_piecewise.py` | Independent analytic reconstruction |
| `code/verify_refined_transfer.py` | Primary exact transfer checker |
| `code/verify_transfer_independent.py` | Independent exact transfer checker |
| `code/verify_all.py` | Integrated short replay |
| `finite/verify_contacts.cpp` | Unchanged exact finite engine |
| `finite/run_finite.py` | Full 125-root execution driver |
| `finite/audit_finite_parameters.py` | Generic source/parameter/arithmetic audit |
| `finite/audit_fixed_native_ranges.py` | Independent fixed-parameter arithmetic audit |
| `finite/audit_records.py` | Complete finite record audit |
| `finite/records/` | All 125 new logs and original manifest |
| `verification/analytic/` | Complete new analytic certificates |
| `verification/` | Audits, reviews, exact comparisons, and replay receipts |
| `sources/` | [Coupled-depth and cubic papers](sources/README.md) in TeX and PDF |
| `figures/` | Vector figures and PNG previews |
| `SOURCES.md` | Provenance and mathematical attribution |
| `PROOF_STATUS.md` | Exact dependencies and trust boundary |
| `SHA256SUMS` | Delivered file checksums |

## Scope

This is exact computer-assisted mathematics with a new complete primary
finite execution and independently reconstructed analytic and scalar
certificates. It is not a proof-assistant formalization or a second
independent complete finite implementation. Reviews and hash checks do not
replace the geometric proof or the mathematical meaning of the algorithms.

The paper also proves additional support restrictions and an adjustable
reflected-hull construction. These are explicitly unused by the numerical
certificate and are presented as concrete further research directions.
