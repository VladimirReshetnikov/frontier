# Exact analytic depth-profile certificates

This component proves the analytic implication used in the paper:

    r^3 < 27 theta  ==>  D_original > 2.0688,
    theta = 40694834/24796875.

Here the body is in minimum-enclosure position, r is its volume divided by
the facet-centroid tetrahedron volume, and D_original is the sum of its four
opposite supporting depths. This component does not establish the finite
contact alternative or the final reflected-hull transfer; those are separate
parts of the enclosing-tetrahedron proof.

## Reproduce

From the directory containing `code`, `data`, and `verification`:

```sh
python3 code/verify_profiles.py data/profiles.json --output verification/primary_replay.json
python3 code/audit_profiles.py data/profiles.json --output verification/independent_replay.json
```

Python 3 and its standard library suffice. Keep assertions enabled; both
entry points reject `python -O`. No optimizer, numerical library, external
network access, or stored numerical search is required. Every acceptance
comparison uses exact integers or `fractions.Fraction`.

The first command reconstructs the primary rational dual, polynomial, and
vertex certificates. The second command imports none of the primary proof
modules. It reconstructs the dual margins directly and independently recovers
the Bernstein vectors from rational evaluations of the displayed formulas.
Additional exact interpolation nodes verify the degree-bounded polynomial
identities, including cancellations in the degree-19 envelope polynomial.
Both commands check the complete real-depth cover and the provenance and
feasibility of every coordinate cap.

The two commands completed in this environment. Their receipts are provided
in `verification/primary.json` and `verification/independent.json`. Runtime
is ordinarily seconds to tens of seconds; it depends on the machine.

## Exact certificate size

- 29 closed intervals cover 1/2 <= alpha_max <= 49/40.
- 58 rational convex-dual diagonal certificates.
- 58 shifted-product envelope intervals, with 2,668 nonnegative Bernstein coefficients.
- 170 affine pair-coefficient intervals, with 3,230 nonnegative Bernstein coefficients.
- 464 exact four-variable box vertices.

The profile [1,41/40] has the smallest amplification margin:

    16 product(U_i) - theta^4 > 0.001522041664837964.

The source data SHA-256 is

    767d09feaa6db3ed13e7b0b486e247b07a95a225c91ffaf7ef2b834c38e7e44c

The rational inequality, not this rounded display, is checked.

## Files and provenance

- `data/profiles.json`: complete frozen exact data and primary certificates.
- `code/verify_profiles.py`: new primary replay and profile geometry checks.
- `code/audit_profiles.py`: new independent profile and dual checks.
- `code/full_product_diagonal.py`: rational dual helper from the supplied asymmetric-contact report.
- `code/certify_sharp_envelope.py`: exact polynomial and vertex helper from the supplied sharp-supports report.
- `code/sharp_independent.py`: separate formula-interpolation checker from the supplied sharp-supports report.
- `verification/`: completed receipts and the analytic proof review.

The reused helpers are unchanged in their mathematical acceptance tests.
The new content is the complete depth-profile cap analysis, the associated
casewise rational parameters, and their primary and independent replays.

The final pair slope is the common rational k=23/4 in all 29 profiles.
The common shifted-envelope slope is b=11/10. The new target exceeds
the added convex-certificate report's target 82029/50000; the independent
checker verifies that comparison exactly.
