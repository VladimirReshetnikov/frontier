# Tilted Product Supports and Effective Excursions for Minimum Enclosing Tetrahedra

## Result

For the supremum `v_*` of minimum-enclosing-tetrahedron volume divided by convex-body volume,

```
9/2 <= v_* <= 9*(10000/16307)^(1/3)
              = 7.646296812523909667795260217369391...
```

The strongest supplied report gave `7.6473833983889972697...` (threshold `326001/200000`). The decrease is `0.0010865858650876019...`, or `0.03452346687867...%` of the old interval width.

The new analytic proof uses a tilted logarithmic product-support objective with penalty `9/5`, a centered-variance bootstrap, a stronger shifted-gap product, effective complementary excursions, and an original-depth upper cap. It transfers the existing finite contact alternative at `163/100` to the new target `16307/10000`.

## Contents

- `tilted_support.tex`, `tilted_support.pdf`: the complete new 12-page paper and source.
- `code/check_transfer.py`: exact rational checker for all new scalar conditions, the cap-cover comparisons and the inherited outward thresholds. Only Python's standard library is needed.
- `verification/transfer.json`, `verification/scalar_checks.log`: fresh output from the checker.
- `verification/inherited_record_audit.log`: fresh audit of the original 125-case records.
- `verification/input_sha256.txt`: SHA-256 identities of all three supplied ZIPs.
- `inherited/`: original support-coupling manuscript (TeX/PDF and figures), the primary exact source, record checker, original primary execution logs, and relevant selected independent/audit materials, copied from the strongest attachment. The original audit's references to other parts of the original report can be resolved in the supplied full archive.

## Reproduce

Run from the top-level directory:

```sh
python3 code/check_transfer.py
python3 inherited/code/check_records.py
pdflatex -interaction=nonstopmode -halt-on-error tilted_support.tex
pdflatex -interaction=nonstopmode -halt-on-error tilted_support.tex
```

The second command checks exact coverage and accounting of the existing records. To execute all original finite proof cases anew (potentially expensive):

```sh
g++ -O3 -std=c++17 inherited/code/verify_contacts.cpp -o verify
./verify 0 125 163 100 16929 8192 16929
```

A C++ compiler supporting signed 128-bit integers is required, with assertions enabled. The original manifest records disjoint case ranges for parallel replay.

## Proof status

This is a mathematical analytic extension of a supplied computer-assisted theorem. The new exact scalar checks were executed successfully; the inherited primary case coverage and source/log hashes were checked anew. The full 8,778,238-node forest was **not** freshly executed in this task, and no new finite forest at the higher target is claimed. The included original proof and logs are the finite premise. No proof-assistant formalization or exhaustive priority claim is made. The exact extremal ratio is still unknown.
