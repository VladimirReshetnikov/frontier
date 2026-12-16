# Complete finite contact verification

The new invocation is:

    theta0 = 821/500
    D0 = 529/256
    parameter tuple = 821 500 16928 8192 16928

The engine is unchanged from the enriched source supplied in the
depth-profiles and cubic-amplification reports. Its SHA-256 is:

    5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c

## Repeat all 125 root cases

From the package root, with a C++17 compiler supporting signed
__int128_t, run:

    python3 finite/code/run_finite.py \
      --source finite/code/verify_contacts.cpp \
      --output verification/replayed_finite \
      --workers 7 \
      --parameters 821 500 16928 8192 16928

Use a fresh, empty output directory. The script compiles with g++ -O3
-std=c++17; assertions remain active. Each root runs in a separate
process. An unresolved cell, exhausted resource cap, failed assertion,
missing case, or nonzero return code makes the run fail.

The computation takes substantially longer than an ordinary document
build. Its elapsed time is preserved in records/run_manifest.json;
reproduction time depends on the machine and worker count.

## Audit the complete new execution

    python3 finite/code/audit_finite_parameters.py \
      821 500 16928 8192 \
      --source finite/code/verify_contacts.cpp \
      --output verification/new_finite_parameters.json

    python3 finite/code/audit_records.py \
      finite/records \
      --source finite/code/verify_contacts.cpp \
      --parameters 821 500 16928 8192 16928 \
      --output verification/new_finite_records.json

    python3 finite/code/audit_finite_source_independent.py \
      finite/code/verify_contacts.cpp \
      verification/new_finite_arithmetic_independent.json

For a fresh replay, replace finite/records by its output directory.
These audits recompute the cap cover, source identity, native arithmetic
envelopes, all-root coverage, headers, return codes, log hashes, and tree
accounting. The mathematical argument for accepting each continuous
cell is in the paper and verification/FINITE_DOMAIN_REVIEW.md.

The record audit does not reexecute every leaf inequality.
The proof rests jointly on the reviewed acceptance logic, exact
arithmetic bounds, and successful complete execution.

## Inherited theorem for the secondary corollary

The supplied complete records at 41 25 16928 8192 16928 are preserved
under finite/inherited_1640. They use the same engine.

    python3 finite/code/audit_records.py \
      finite/inherited_1640 \
      --source finite/code/verify_contacts.cpp \
      --parameters 41 25 16928 8192 16928 \
      --output verification/inherited_finite_records.json

Its parameter-specific independent arithmetic companion is
finite/code/audit_finite_source_independent_1640.py.
This inherited execution supports the analytic-only corollary.
The main theorem uses the new complete execution.
