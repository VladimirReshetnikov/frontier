# Proof status and dependencies

## The claim

For every compact three-dimensional convex body K with nonempty interior,
the minimum volume m(K) of an enclosing tetrahedron satisfies

```text
m(K) / |K| <= (36450000/82121)^(1/3)
           = 7.6280658676681990701222764171081301249079055125...
```

The cube supplies the lower endpoint 9/2. The reported improvement is relative
to the three actual supplied reports. Neither the exact value of the universal
constant nor a worldwide priority claim is asserted.

## Logical dependencies

1. **Minimum-enclosure normalization.** A minimum enclosing tetrahedron exists.
   Its facet centroids lie in K. Affine normalization gives P contained in K,
   a minimum enclosing tetrahedron -3P, and m(K)/|K| = 27/r, where
   r = |K|/|P|. Write D for the sum of opposite supporting depths and L = 1+D.

2. **The target contradiction.** Assume r^3 < 27 theta with
   theta = 82121/50000. Corner products, mixed support budgets, contact
   constraints and the volume-defect inequality follow from the geometric
   lemmas proved in the paper.

3. **Analytic depth authorization.** The complete 63-profile exact certificate
   excludes D <= 12929/6250. All 803 polynomial subintervals cover their
   prescribed closed domains. The two pair-product pieces are used only on
   their certified active intervals; the deficit domain is subdivided at the
   crossing. Separate concavity is applied within each of the resulting 516
   boxes. All 3,385 distinct grid-vertex margins are strictly positive.

4. **Reflected transfer.** Let lambda = (4235/2048)/D. The contracted contact
   hull has total depth 4235/2048. The new mixed-support cap is kept coupled to
   the original D, then proved monotone after contraction. Two exact rational
   hole tests place every complementary excursion pair in the union of the
   five finite rectangles. The original-depth row maximum, corner budget and
   defect budget satisfy the stronger finite domain.

5. **Complete finite alternative.** The unchanged enriched native engine is
   run at `821 500 16940 8192 16940`, corresponding to theta0 = 821/500 and
   D0 = 4235/2048. All 125 roots must finish successfully. The arithmetic
   audits justify native integer evaluation; the source reviews explain why
   accepted cells cover continuous real contact configurations. The record
   audit checks the entire completed execution, not selected cases.

6. **Contradiction and endpoint.** The finite alternative contradicts the
   transferred configuration. Therefore r^3 >= 27 theta and
   27/r <= (36450000/82121)^(1/3). Strict integer cube comparisons enclose the
   endpoint between 7.628065867668199 and 7.628065867668200.

## Exact coverage and receipts

The final native record audit passed all **125 of 125** roots with **zero unresolved cases**. The completed forest has **20,295,723 nodes**, maximum subdivision depth **35**, **13,600,634 accepted leaves** and **3,498 empty leaves**. The exact counts for all branching types and defect leaves are in the audit JSON.

The primary analytic certificate checks 126 rational convex duals, 393 row
envelope intervals, 410 restricted pair intervals and 25,868 Bernstein
coefficients. A separate implementation reconstructs 26,654 coefficients;
the extra 786 are explained by degree elevation. It also matches every grid
vertex and its exact margin. The minimum amplification margin is

```text
46327074244468353599433209841247711
/
76293945312500000000000000000000000000 > 0.
```

The analytic parameter SHA-256 is

```text
8fda72237dd520401120b8a5e6c8cdc89f5be01cd9040cd003ce807ce732e2e6
```

The native mathematical source SHA-256 is

```text
5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c
```

The exact completed finite totals are supplied in
`verification/finite_records_audit.json`; the full native logs and original
manifest are in `finite/records/`. The delivered integrated replay receipt is
`verification/replay/summary.json`. Its seven steps regenerate and independently
audit the analytic data, check the transfer twice, run the two native arithmetic
audits, and audit all completed finite records.

Some review notes describe their historical review stage, when the full native
execution was still running. Those notes establish source or manuscript facts
within their stated scope. The final finite receipt and integrated replay are
the completion records; the historical review notes are not used as substitutes.

## What is independent, and what remains trusted

The independent analytic checker imports no primary proof-formula module. It
reconstructs polynomial coefficients from rational evaluations and finite
differences. The two scalar implementations are separate. Two independent
arithmetic audits bound the operations at the new native parameters. The full
native finite traversal has one implementation and one complete new execution;
it is not described as an independently repeated full traversal.

The proof remains dependent on the mathematical correctness of the geometric
reductions, the reviewed algorithms and their implementations, Python's exact
integer and rational arithmetic, the C++ compiler and audited native arithmetic,
and the successful execution. This is computer-assisted mathematics, not a Lean
or Rocq formalization. Hashes identify files; they do not prove the mathematical
meaning of the code.

The short command `python3 code/verify_all.py` audits the completed native
records without rerunning the native traversal. The README separately gives
the full traversal command. Assertions must remain enabled. A missing root,
unresolved cell, failed assertion, nonzero exit or unfinished manifest invalidates
the finite premise.

## Components not used to establish the numerical endpoint

The support-circuit restrictions and adjustable reflected-hull construction in
the paper are proved supplementary results. They are not assumed by the final
numerical certificate. The plots, floating-point exploration, printed decimal
approximations and elapsed times are also not proof inputs. The two affine
pieces are compared numerically only to explain the improvement in the sufficient
test; a failed one-piece test is not claimed to be a geometric counterexample.
