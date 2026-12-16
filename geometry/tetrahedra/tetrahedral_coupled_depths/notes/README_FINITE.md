# Finite contact certificate at theta0 = 1.638

The archive supplies an unchanged exact C++ verifier and a newly completed
parameter run. `finite/records/run_manifest.json` has status `PASS`; all
125 roots succeeded with 24,204,127 total visited nodes.
The authoritative parameter tuple is:

```
819 500 16930 8192 16930
```

These encode theta0=819/500, D0=8465/4096, and equality of the two source
depth parameters (which makes the support budget constant).

## Short audit

From the archive root, with ordinary Python 3 and assertions enabled:

```sh
python3 finite/audit_new_finite.py --source finite/verify_contacts.cpp \
  --records finite/records --output verification/replayed_finite_audit.json
```

This re-derives the constants, cap cover, exact row-vertex scale, arithmetic
bounds, and root decoding. It then checks all 125 source/log/parameter records
and forest identities. It does not rerun the subdivision.

## Complete fresh replay

From the archive root, using a C++17 compiler with signed 128-bit integers:

```sh
python3 finite/run_finite.py --source finite/verify_contacts.cpp \
  --output verification/replayed_finite --workers 8
python3 finite/audit_new_finite.py --source finite/verify_contacts.cpp \
  --records verification/replayed_finite \
  --output verification/replayed_finite_audit.json
```

The output directory must be fresh and empty. Never pass `-DNDEBUG` to the
compiler or Python's `-O` flag to the audit. Any unresolved cell, nonzero return
code, failed assertion, resource limit, or incomplete root set is a failed
proof computation. Multiple processes are required only for speed: one may
use `--workers 1`, because the driver still gives each root its own process
and node cap.

The unchanged source hash is
`2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b`.
The exact arithmetic and continuous-domain proof argument are described in
`notes/FINITE_EXTENSION_NOTES.md` and the manuscript. A record audit complements,
and does not replace, that mathematical argument.
