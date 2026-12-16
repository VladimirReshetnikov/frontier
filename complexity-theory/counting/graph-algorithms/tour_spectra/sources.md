# Source notes

## External theorem statements

The repository revisions follow the [ProveIt catalog](https://github.com/VladimirReshetnikov/ProveIt/tree/main/docs/theorems/web). Only the computational inputs specified in the paper are needed. The catalog supplies navigation and provenance. The number theory results in AxiomMath and the integer multiplication manuscript are unnecessary for this argument.

- [main_full_version.tex](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/main_full_version.tex) has Git blob ID `f7af85e623b58e0ca9f4b9416916d442defa963a`.
- [quantitative-reduction.tex](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex) has Git blob ID `80389ac39d987133b71b2ddc2593e6fcdd99871a`.
- [quantitative-contraction.tex](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex) has Git blob ID `51ba54efc29f51bbc0426f848003030da484f354`.
- [378.md](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/378.md) has Git blob ID `223bbe187394bffca8a2c7ba1656538bfba26e3b`.
- [PaperIndex.lean](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/eth/proof/PaperIndex.lean) has Git blob ID `feb17e702ea525781ea3bb4755c3a9d5223e79b5`.

Use the Boolean tensor contraction statement tagged `thm:tensor-contraction` in the second file with polynomial length parameter equal to one. The third file contains the manuscript proof. The fourth file describes the scope of the Lean formalization. In the last file see the entries for Theorems A(b), B and D(b), especially `PaperIndex.cliquesOfAllLevelsInCountedOperations`. The proof of Section 8 uses integer tables of polynomial bit length and allows fixed polynomial simulation overhead. The relevant numerical interface is also stated explicitly in [Hajiaghayi and Mittal, Section 5](https://arxiv.org/abs/2612.02338).

The supplied manuscript is a new mathematical argument using those theorem statements. This package does not include a replay of any external formal proof, and no external source code is vendored.

## Closest comparisons examined

- [Ajaykrishnan E S, Lokshtanov, Saurabh and Xue](https://arxiv.org/abs/2612.06420) give minimum-preserving directed sparsification. The proof here adapts the conditional-frequency construction and keeps a separate first tour per residue.
- [Koana, Kumabe and Nederlof](https://arxiv.org/abs/2612.05927v2) give deterministic Hamiltonicity and discuss weighted sparsification.
- [Chen, Mao and Zhang](https://arxiv.org/abs/2612.05587) develop decision sparsification for set cover.
- [Tulsyan](https://hexagonmath.org/2610.00672v1) treats sparse tour counts and weighted variants. The work here uses block encodings and cancellation to meet the scalar contraction interface.
- [Hajiaghayi and Mittal](https://arxiv.org/abs/2612.02338) treat large costs and local signs for tree problems.

The comparison is limited to sources located by December 12, 2026. It is not a certificate of priority.
