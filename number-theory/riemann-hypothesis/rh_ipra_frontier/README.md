# Ordinary RH in iPRA

This is the follow-up to the report added at 934db895657fa905dc64ad4f6b735c264f42b3a8 in [VladimirReshetnikov/RH](https://github.com/VladimirReshetnikov/RH). The final source pin for this review is [6ec4407de](https://github.com/VladimirReshetnikov/RH/commit/6ec4407dec23cddcf28b073bcccbe46b92ba9cf6), 453 first-parent steps from the baseline. It is a research plan. No changes have been applied to the repository.

## Reading order

Open rh_ipra_frontier.pdf. Section 1 maps all nine tasks of the earlier report. Sections 4 through 8 explain the local obstruction, replacement and CM program. Sections 9 through 14 treat replay, global construction, rank, prices and both query instances. Sections 15 and 16 give an implementation order and the supplemental commit review. All source links are pinned, except where the text explicitly describes a branch.

## Reproduction

Run the following from the extracted directory. Tectonic needs Latin Modern Roman, Liberation Sans and DejaVu Sans Mono. A TeX installation with XeLaTeX and the same fonts can also build the paper in multiple passes.

```sh
tectonic rh_ipra_frontier.tex
python3 tests/run_all.py
lean lean/Frontier.lean
lean lean/Euler.lean
```

Use Python 3.10 or later with SymPy 1.14.0. The new checks and their output are in tests. The two standalone Lean files import Std and were run with Lean 4.32.0. Their axiom listings are in lean. The file Euler.lean checks the polynomial parts of the theta addition argument, including the Wronskian step. The series induction and the object-language proofs remain work to do.

Both files under outlines are proposed project modules. They have not been elaborated. They adapt the structures and proof bodies of TerminalNullCouplingThetaProductFloor, TerminalDeterminantValuationNet and TerminalDeterminantPrincipalNet in the linked repository. Use them in the root iPRA project with its own imports and toolchain. For example, from a checkout with the relevant dependencies built, run lake env lean on each file by its absolute path. Do not import the ordinary mathematical project into iPRA.

## Evidence

The primary review ends at d0a904f4e8e885ba7edfeacb6e6bfebc7cffd1a8, the 430th commit. The 23-commit supplement ends at 6ec4407dec23cddcf28b073bcccbe46b92ba9cf6. The supplied tables are tab-separated UTF-8.

- audit/commits.tsv lists the first 430 commits. Its paths field is the number of files in the commit.
- audit/files.tsv gives the union of paths in that interval and the first and last chronological commit numbers. The new_import column marks newly imported Lean modules.
- audit/declarations.tsv is a lexical index of affected Lean declarations, excluding the umbrella. Append .lean to each module path. Counts are not proof validation.
- audit/update.tsv gives the following 23 commits and their paths, separated by vertical bars.
- audit/repository-tests.txt and audit/repository-tests-update.txt record the 67 and 73 tests, respectively. The second run includes the first set. The scripts were reconstructed from source and patch records. To repeat from the supplemental checkout, run python3 -m unittest discover -p '*.py' -v from pra/docs/reports/rh_ipra_last_mile/tests.
- SHA256SUMS covers the distributed files other than itself. Recompiling the PDF can change its hash.

The source review and these checks do not establish that either full Lean project builds. The paper identifies the outstanding uniform arithmetic proofs and the assumptions of every proposed reduction.
