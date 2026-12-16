# Beyond nonautomaticity

## Edit distance and mixed-base separation for the digits of π

Research manuscript for Vladimir Reshetnikov, 13 December 2026.

**Normality and simple normality of π are not proved.** The main result is a rigorous weaker consequence, stated with its arithmetic dependency. All eight supplied manuscripts, including the weighted-block and common-denominator papers added during this investigation, are accounted for.

## Main result

For a finite target v, let p_v(k) count its distinct consecutive length-k factors. Fix an integer base b≥2, integers C,k0≥1, and 0<α<1. Assuming the displayed curve-period Subspace Theorem, the minimum edit distance from the digits of π on [ceil(N^α),N) to **any finite word v satisfying p_v(k)≤Ck for every k≥k0** grows faster than log N. This holds also for full prefixes.

Insertions, deletions, and substitutions each cost one. The target length, phase, and construction may change with N. The result covers every fixed linear complexity constant, constant-length substitutions on arbitrary fixed finite alphabets, fixed-state index automata, and bounded-interval rotation codings. A piecewise version charges edits plus model joins.

The main additions relative to the supplied antecedents are the finite vocabulary transport inequality, its dyadic edit consequence for all fixed C, the switching version, and uniform labelled mixed-radix and growing-affine applications. The unit and weighted arithmetic and growing BBP rational truncations are credited to earlier supplied manuscripts. No claim of exhaustive literature priority is made.

## Dependency guide

| Result | Input |
| --- | --- |
| Finite vocabulary-to-edit inequality and dyadic word principle | Elementary combinatorics; full proofs included |
| Superlogarithmic editing for π, labelled radix schedules, growing rational affine families | Precisely stated curve-period Subspace Theorem from the requested OpenAI commit |
| Logarithmic editing against all bounded-period words, including model changes | Classical published irrationality measure μ(π)<8 |
| Exact lower bound of 5,613 edits at 65,536 binary digits, for p_v(k)≤2k | Outward-rounded integer Machin enclosure and finite transport |
| BBP tail, discrepancy and Fourier difference estimates | Classical BBP identity |
| Eventual growing BBP block-label agreement | Classical μ(π)<8; no onset threshold asserted |
| Normality implication, biased Bernoulli example, square-position example | Elementary arguments included |
| No universal divergent edit rate across abstract ST fields | Separate sparse-field construction from the eighth paper; new short consequence included |

The source interface and selected wrappers were inspected, but the upstream Lean dependency graph was not rebuilt. The paper proofs are not new Lean formalizations. The sparse-field theorem is a supplementary dependency and is not used to prove any result about π.

## Paper guide

- Sections 1–4: comparison with all eight inputs, exact arithmetic theorem, short unit induction, uniform nonrepetition for labelled changing radices.
- Sections 5–7: finite edit inequality, dyadic argument, automata and substitution applications, changes of model.
- Section 8: simultaneous affine families (Aπ+B)/D, with arbitrary B and log(|A|D)≤f(N)=o(N^α).
- Sections 9–11: why the result is weaker than normality, classical unconditional bound, common-denominator and sparse-field information.
- Sections 12–13: BBP transfer estimates, label boundaries, a deterministic nonnormal example with edit scale Θ(sqrt(N)).
- Sections 14–15 and appendix: exact certificates, remaining cancellation target, source pins and proof status.

## Finite certificates

These are **lower bounds against the full target classes**, not exact minimum distances.

| Binary prefix length | Longest repeated factor | C=2 | C=8 | C=32 | C=128 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,024 | 18 | 89 | 68 | 44 | 0 |
| 4,096 | 23 | 359 | 273 | 223 | 127 |
| 16,384 | 30 | 1,411 | 1,084 | 906 | 774 |
| 65,536 | 30 | 5,613 | 4,341 | 3,627 | 3,173 |

The target condition is p_v(k)≤Ck for every integer k≥1, over the binary alphabet, with arbitrary finite target length. A zero entry means this certificate supplies no positive bound.

The 65,536-bit prefix comes from Machin's identity with outward integer rounding, not an external digit file. Its SHA-256 digest **excluding the trailing newline** is:

    f426728af960c3643988599947be1c34fefdbb89345be29e889a8d72301162b9

Transport enumeration checks 65,025 binary word pairs, 4,047,870 interval inequalities, and 2,618,340 no-repeat cases. Piecewise checks cover 261,121 pairs for each of two classes. BBP checks include 195 tails and 57 nonempty growing blocks. Finite checks do not establish an asymptotic limit.

## Reproduce

Use Python 3.10 or newer with assertions enabled; no external packages or network are required for verification.

~~~sh
./verify.sh
~~~

Or run separately:

~~~sh
python3 code/certify_pi_edits.py
python3 code/check_edit_lemma.py --output checks/edit_lemma_checks.json
python3 code/check_bbp.py
~~~

The programs overwrite their recorded results. The exhaustive enumeration records elapsed time, so that JSON digest can change without changing the mathematical results.

Build the standalone TEX:

~~~sh
./build.sh
~~~

This chooses Tectonic when available and otherwise uses a complete TeX Live installation through latexmk. Tectonic may fetch missing TeX packages on a first run. The delivered PDF was compiled with Tectonic. No external figures, bibliography database, or third-party source trees are required.

Before rebuilding, verify the delivered bytes:

~~~sh
sha256sum -c SHA256SUMS
~~~

## Contents

- **pi_edit_distance.tex**, **pi_edit_distance.pdf**: complete paper.
- **SOURCE_AUDIT.md**, **source_manifest.json**: pinned source identities, input archive hashes, inspected interfaces, attribution and verification scope.
- **REVIEW_NOTES.md**: internal mathematical argument checks; not independent expert review or kernel certification.
- **code/**: three exact verification programs.
- **checks/**: certified digits and complete JSON certificates.
- **build.sh**, **verify.sh**, **SHA256SUMS**: reproduction and integrity.

The remaining BBP task is cancellation of every fixed nonzero Fourier character along one specified rational phase sequence. The paper gives difference estimates that transfer such cancellation if established. They do not establish it.
