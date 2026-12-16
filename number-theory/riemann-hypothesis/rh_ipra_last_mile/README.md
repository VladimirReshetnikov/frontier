# From the Lean proof of RH to a derivation in iPRA

This is an independent source review and proof plan. It does not assert that the requested derivation has been constructed. No changes to the RH repository are needed to use the archive.

## Reading order

1. Open rh_ipra_last_mile.pdf. Its source is rh_ipra_last_mile.tex. Hyperlinks on theorem names lead to the reviewed sources.
2. For the global target read sections 1, 4 and 9.4. For the calculation with several local maps read section 5, especially 5.4. For the active series code read sections 6, 7 and 10.1.
3. The Lean files in lean/ were checked with Lean 4.32.0 and Std. They establish parts of the finite arithmetic. The two files in outlines/ are project-specific conditional proposals that have not been elaborated.
4. The exact finite tests use synthetic examples. They make no assertion of a uniform solution for the arithmetic family.

## Rebuilding and rerunning

From this directory use Tectonic with the system fonts Latin Modern Roman, Liberation Sans and DejaVu Sans Mono. XeLaTeX with the corresponding packages and fonts is another option. Run XeLaTeX at least twice.

    tectonic rh_ipra_last_mile.tex

The standalone proofs need Lean 4.32.0, with no mathlib checkout. Use a Lean binary for this version, or select the corresponding toolchain with elan.

    lean --version
    lean lean/Accounting.lean
    lean lean/Packing.lean
    lean lean/Selection.lean
    python3 tests/verify.py
    python3 tests/worked.py

Use Python 3.10 or newer, with assertions enabled. No third-party packages are needed. The exact maximal-minor calculations in verify.py can take a minute. Captured results are in lean/checks.txt, tests/results.txt and tests/worked-results.txt. The Lean output reports axioms for selected declarations. These checks do not cover the RH repository or the proofs written as mathematical arguments in the article.

## Source evidence

Main revision https://github.com/VladimirReshetnikov/RH/commit/3e8473d9eeee4a5a0fe6afef1e4db37556109035

Series follow-up through https://github.com/VladimirReshetnikov/RH/commit/ec9cf13532791a750e0ab52fa530b1d040db73c5

The main audit freezes the endpoints and reference files at the first revision. Follow-up commits are listed separately and treated explicitly in the text. The history samples are selected source evidence. They are not an exhaustive first-parent history. The declaration index is lexical. To compare the main manifest with a repository containing that Git revision, run

    python3 audit/check_snapshot.py /path/to/RH

The script reads Git objects without changing branches. It was not run against a local Git checkout. TSV files use UTF-8, a header and tab separators. Blob IDs are Git object IDs.

## Project integration

Use separate checkouts of the appropriate revision and the toolchain selected by each project's files. These suggested commands for the full repository were not run during this review. From the RH root at the main revision, with dependencies installed, start with

    lake build IPRADerivations.AnalyticNumberTheory.GRH.Completion.OrdinaryQueryLocalNorms
    lake build IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalNullCouplingThetaJetProduct
    lake build IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalNullCouplingThetaSelector
    lake build IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalNullCouplingFiniteSelector
    lake env lean /absolute/path/to/outlines/Integration.lean

From the RH root at the follow-up revision use

    lake build IPRADerivations.Algebra.FiniteSeries.WordProjection
    lake build IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalNullCouplingThetaJetWords
    lake build IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalNullCouplingThetaComparison
    lake env lean /absolute/path/to/outlines/WordRead.lean

The reference development has its own Lake project under grh/Lean/grh. Run lake build Main there. Verify the root project audit targets IPRADerivations.Checks.ExistenceMeans and IPRADerivations.Checks.Axioms separately. For a future completion also inspect the axioms and type of the final theorem directly. The reference theorem, the standalone finite checks and the embedded derivability judgment are three different results.
