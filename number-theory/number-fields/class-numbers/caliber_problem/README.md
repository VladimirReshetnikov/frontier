# The caliber problem for real quadratic fields

All real quadratic fields with at most 1000 reduced forms, given the Lean-verified
Riemann hypothesis for the Dirichlet L-functions of real quadratic characters.

- `paper/caliber.pdf` — the paper (source `paper/caliber.tex`; the numbers it quotes are in
  `paper/numbers.tex`, `table_small.tex`, `table_cumulative.tex`, all written by
  `code/postprocess.py` from the computation).
- `data/` — the lists and the logs of the computation.
- `code/` — every program used.

## What is proved

The *caliber* κ(D) of the real quadratic field of discriminant D is the number of reduced
primitive binary quadratic forms of discriminant D (a > 0, ω = (b+√D)/(2a) > 1, −1 < ω′ < 0);
it is the sum over the ideal classes of the periods of their continued fractions.
Siegel's theorem gives finitely many fields of each caliber, ineffectively.

**Theorem.** The real quadratic fields of caliber at most 1000 are exactly those listed in
`data/caliber_le_1000.txt`. Counts and largest discriminants for each caliber are in
`data/caliber_counts.txt`.

**Input.** The only fact about zeros that is used: for every positive fundamental discriminant
D, the zeros of L(s, χ_D) in 0 < Re s < 1 lie on Re s = 1/2. This is a special case of
`LFunction_eq_zero_re_of_isPrimitive` in `Analysis/GeneralizedRiemannHypothesis/Lean/grh`
of the ProveIt repository. That Lean development was **not** rebuilt here (it needs about
24 GB of memory); the result is a theorem to the extent that this input is.

## Structure of the proof

| Range of D | Method | Uses the input? |
|---|---|---|
| D ≤ 4·10^8 | exact κ(D) for every discriminant, by enumerating all reduced forms (`tierA.c`) | no |
| 4·10^8 < D ≤ 1.5·10^10 | for each fundamental D a certificate that κ(D) > 1000: either an analytic test with the actual χ_D(p), p ≤ 97, or more than 1000 reduced forms with small leading coefficient, integers only (`tierB.c`); the few D with neither get κ(D) computed exactly | analytic test only |
| D > 1.5·10^10 | explicit lower bound for L(1, χ_D) and the identity Σ log ω = h·R | yes |

## Files in `data/`

| File | Content |
|---|---|
| `caliber_le_1000.txt` | lines `D κ(D)` for every fundamental D > 0 with κ(D) ≤ 1000 |
| `caliber_counts.txt` | lines `m N(m) Dmax(m)` for m = 1, …, 1000 |
| `class_number_one.txt` | lines `D d period` for the fields of class number one with period ≤ 1000 |
| `cycles_le_100.txt` | lines `D κ h  cycle lengths` for the fields of caliber ≤ 100 |
| `tierB_uncertified.txt`, `tierB_uncertified_exact.txt` | discriminants above 4·10^8 not certified by `tierB`, with their partial counts, and their exact calibers |
| `constants_M1000.txt` | the analytic constants (40 digits) |
| `run_log.txt` | output of the two main runs |
| `checks_log.txt` | output of all the check scripts |

## Reproducing

Requirements: `gcc` with OpenMP, Python 3 with `mpmath` and `numpy`, a LaTeX installation.
The main runs took 18 minutes (Tier A) and 12 minutes (Tier B) on two cores and need little memory.

```
cd code
./run_all.sh              # constants, Tier A (D <= 4e8), Tier B (up to 1.5e10)
gcc -O2 -o cycles cycles.c -lm
python3 postprocess.py    # lists, tables, numbers.tex (reads data/tierA_kappa_le_1000.txt written by run_all.sh;
                          # that file is caliber_le_1000.txt without its header line and is not shipped)
cd ../paper && pdflatex caliber && pdflatex caliber
```

Checks (each prints its own verdict):

```
python3 ref_small.py 3000        # definition vs parametrisation; cycle identity to 15 digits (D < 700)
python3 check_identity.py 6000   # sum log(omega) = sqrt(D) L(1,chi_D)/2 for all fundamental D < 6000
python3 check_tierB.py           # brute-force re-computation of tierB on two test ranges
python3 check_tierB_large.py     # same, on a range where the certificate needs A > 4096
python3 test_inequality.py       # the explicit inequality against true values of L(1,chi_D)
python3 spot_check_tierA.py      # single-discriminant recomputation of a sample of the Tier A list
python3 check_pretest.py         # soundness of the analytic pre-test on exact data, M = 100
python3 check_overlap.py         # soundness of the M = 1000 certificates where exact calibers are known
```

## What was and was not checked

- The full runs of `tierA` and `tierB` were made once, on one machine. They were not
  replicated independently; only the test ranges above were recomputed by separate programs.
- `tierA`, the integer certificates of `tierB` and `cycles` use integer arithmetic only.
  The analytic certificates of `tierB` use double precision with a margin of 10^-9 on the
  logarithm; the constants are computed with 40 digits and rounded in the safe direction.
- Classical facts (class number formula, partial fractions of L′/L, cycles of reduced numbers
  and ideal classes) are quoted from the literature; the normalisations were tested numerically.
- The claim that no complete list was known beyond caliber one (and half of caliber two)
  rests on a targeted literature search, not an exhaustive one.
