# Tangent-plane surplus and certificate transfer for minimum enclosing tetrahedra

**Result:** `9/2 <= v_* <= 9*(100000/162139)^(1/3) = 7.660903868745173...`.
The strongest supplied endpoint was `cube_root(450) = 7.663094323935531...`.
The new endpoint lowers it by about 0.0021904552 (0.06925% of the prior interval width).

## Contents

- `tetrahedral_tangent_transfer.tex` and `tetrahedral_tangent_transfer.pdf`: 14-page paper, including geometric reductions, new tangent-plane depth gap, exact transfer inequalities, inherited finite alternative, and lower-bound proof.
- `code/verify_transfer.py`: exact rational verifier for the new depth-gap certificate and all analytic parameter comparisons. Python 3.8+ standard library only.
- `verification/new_certificate.json`: output of the completed new run, 5,949 nodes, 2,975 accepted leaves, no failures.
- `verification/retained_*_audit.json` and `reflected_record_audit.txt`: outputs of the original reports' record/constant checks, rerun here.
- `dependencies/`: exact copies of the two uploaded ZIP archives, including the retained-depth source, PDF, verifiers and completed historical case logs.
- `PROOF_AUDIT.md` and `SHA256SUMS.txt`: scope and file integrity.

## Verify the new result

From the extracted directory:

```sh
python3 code/verify_transfer.py > replay.json
cmp replay.json verification/new_certificate.json
```

Do not use Python's `-O` option (assertions are part of the verifier). The new calculation uses only arbitrary-precision integers and rational arithmetic. Its interval scores cover continuous real boxes, not sampled deficit vectors. A common mixture parameter is selected per accepted box, and both children are visited on a split. The node/depth caps trigger failure, never acceptance.

## Audit or replay the inherited finite theorem

The new result uses the **unchanged Theorem 9.2 (Finite contact alternative)** of the retained-depth report at threshold 81/50. Extract its original ZIP archive from `dependencies/`. From the extracted retained-depth directory:

```sh
python3 code/check_constants_and_records.py
python3 code/check_depth_gap.py
python3 code/check_display_constants.py
sha256sum -c SHA256SUMS.txt
g++ -O3 -std=c++17 code/verify_162.cpp -o verify_162
./verify_162
```

The last command replays the entire inherited certificate and can be computationally expensive. The optional ranges `[0,42)`, `[42,84)`, and `[84,125)` can be checked in parallel. The independent C++ implementation and historical completed logs are also in that dependency. See its README for the exact commands. In this investigation the original hashes and record/constant scripts were checked, and the new four-deficit verification was run in full; **the entire original forest was not freshly rerun**. Record checks alone do not replace the inherited acceptance predicates. The proof is computer-assisted and explicitly depends on the inherited certified statement, not a new stand-alone verification of it.

## Build

```sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_tangent_transfer.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_tangent_transfer.tex
```

No external figures or bibliography engine required. The mathematical paper was rendered and checked for layout. The exact sharp value is unresolved; no exhaustive priority search or proof-assistant formalization is claimed.
