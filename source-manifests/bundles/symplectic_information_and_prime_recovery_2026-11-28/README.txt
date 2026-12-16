SYMPLECTIC INFORMATION LOSS AND NEARLY LINEAR PRIME RECOVERY
Research archive prepared for Vladimir Reshetnikov — November 28, 2026

START HERE

  papers/cycle_information.pdf
    Almost every parity bit can survive while all testing power is lost
    14 pages. Complete unconditional finite-field and asymptotic proofs.

  papers/prime_sparse_recovery.pdf
    Nearly linear prime samples with sharp sparse error correction
    9 pages. Complete proof using the repository's Dirichlet-GRH and
    small-bias prime-set results, plus two explicitly cited published inputs.

The corresponding editable LaTeX sources are in papers/. The main paper's
figure is in figures/. Compile from the papers/ directory: the paper and its
figure deliberately have the same base filename but different directories.

MAIN RESULTS

1. General graph likelihood and information under linear compression.

   Choose independent uniform nonzero vectors in F_q^(2n), put N=q^(2n),
   and observe their symplectic pairings along the edges of a graph G.
   Compare their joint law P with the product Q of the EXACT edge marginals.
   The first likelihood correction is N^(-1) times the character sum over
   rank-two alternating frequency matrices whose supports are not stars.
   A fully explicit uniform O(N^(-2)) remainder is proved.

   Every surjective linear summary keeps exactly the frequencies lying in
   its dual subspace. Their count is the leading chi-square coefficient.
   For a binary complete graph K_s this coefficient is

     R_s = ((2^s-1)(2^s-2))/6 - s(2^(s-1)-1) + s(s-1)/2.

   All cycle parities retain

     C_s = ((2^(s-1)-1)(2^(s-1)-2))/6.

   Hence C_s/R_s tends to 1/4 even though the fraction of linearly
   independent coordinates retained tends to 1. At s=4 the counts are
   13 and 7: six diamond parities are lost.

   For s=o(sqrt(n)), the paper proves exact many-block Gaussian testing
   profiles. A further explicit subclique/cycle compression retains a
   fraction 1-o(1) of independent coordinates while changing total
   variation from a limit of 1 to a limit of 0. Full data permit vanishing
   error; the compressed experiment has limiting error 1/2.

   This is a testing-information statement, not a Shannon-entropy claim.
   It describes a specific compression, not every compression of that
   dimension. Subclique restriction itself causes exponential information
   loss; the cycle projection adds its factor of 1/4. The full and cycle
   score formulas use only matrix nullity and elementary graph statistics,
   so they are computable by Gaussian elimination.

2. Distinct small-prime samples with nearly linear dependence on sparsity.

   Let D distinct primitive Dirichlet characters have conductors <= Q,
   let 1 <= k <= D, 0 < epsilon < 1/2, and s=min(2k,D). Using the
   repository's Dirichlet-GRH input, a set of distinct equally weighted
   primes exists with

     m <= C epsilon^(-2) s log(eD) log^2(2s/epsilon),
     max(P) <= C epsilon^(-2) s^2 log^2(2Qs/epsilon),

   preserving all s-sparse squared lengths to relative error epsilon.
   Exhaustive sparse least-absolute-deviation decoding corrects arbitrary
   errors and known erasures whenever

     e + 2t < (1-epsilon)m/s.

   With 2k <= D and no erasures, this approaches the sharp worst-case
   corruption fraction 1/(4k). An explicit stability bound covers
   additional background noise. The count is nearly linear in k; the
   prime-height order is unchanged from the source result.

   The small prime set is obtained by an existence/probabilistic argument.
   Neither finding a certified optimal sample nor exhaustive decoding is
   claimed polynomial-time at the sharp correction radius. The former
   repository result has a convex decoder at a larger sample count.

   The proof uses a UNIFORM finite population of distinct primes first,
   then a bounded-row concentration theorem and the convex-order comparison
   for sampling without replacement. It never treats the original smooth,
   nonuniform prime measure as a uniform set.

SOURCE CHECKPOINT AND PRIOR WORK

Repository:
  https://github.com/VladimirReshetnikov/ProveIt
Commit:
  22cb158b557d0da140ca73059e58aeb3e887f832
Relevant paths, relative to Analysis/GeneralizedRiemannHypothesis/:
  Article/sections/cmp.tex — cycle/cactus and overlapping-pairing experiments
  Article/sections/prd.tex — small-bias prime sets, decoder, obstruction,
                            and open question 7
  Article/sections/eul.tex — smooth prime character Gram estimate

Both manuscripts identify exact source labels and give bibliographies.
The main proof uses a finite-field idea from this project without RH/GRH.
The arithmetic proof takes Dirichlet GRH and the source prime-set lemma
as explicit analytic inputs; no fresh complete RH build is claimed here.

The comparison included all 32 merged article source sections and extracted
text from 54 incoming packets (49 in the GRH project and 5 at repository
root). Fourteen GRH-project packets were not inspected: 12 p-adic packets
outside these directions and 2 archives exceeding the retrieval route's
binary-size limit. verification/source_manifest.json records file hashes
and scope. The complete source repository is not duplicated in this ZIP.

No matching result was found in that bounded comparison and the primary
literature examined. This is not a certificate of worldwide novelty,
external peer review, or resolution of a named major open conjecture.
Classical rank counts, Fourier methods, concentration and sampling results
are credited explicitly. These are proposed research contributions with
complete supplied proofs and reproducibility materials.

VERIFICATION

  code/verify_graph_rank.py
    Exact rational Fourier laws against 50,976 direct binary nonzero-vector
    assignments; full and cycle frequency counts and score formulas on
    K_3, K_4, K_5; exact K_4 total-variation formulas.
    Output: data/graph_rank_checks.json.

  code/verify_odd_field.py
    881 exact Fourier-coefficient comparisons over F_3 and F_5 against
    18,432 direct vector assignments, plus general-field clique counts.
    Output: verification/odd_field_checks.json.

  checks/verify_prime_example.py
    A 16-by-16 character matrix evaluated at 16 explicit primes, with
    A^T A = 16 I exactly. Checks all 9,180 pairs of the 136 two-factor
    packets, their minimum distance 4, and an explicit two-error ambiguity.
    Output: checks/prime_example_certificate.json, including the full matrix.

  formal/K4Certificate.lean
    Eleven finite combinatorial assertions checked by Lean 4.35.0 using
    ordinary decide, with no sorry, native_decide, or additional axioms.
    The dependency printout uses at most standard propext.
    Scope: the 4-vertex encoding, counts, Walsh energies and orthogonality.
    The paper supplies the Pfaffian-to-rank bridge. The general Fourier,
    probability limits and prime-recovery theorems are NOT fully formalized.
    Output: verification/lean_kernel_check.txt.

  verification/review_record.txt
    A separate in-session research agent independently checked both proofs
    and the final transcription. This is not an external referee report.

  verification/pdf_layout_checks.json
    All 23 final PDF pages rendered and inspected; no overfull boxes or
    unresolved references in the final builds. See build_summary.json.

REPRODUCING THE ARTIFACTS

Requirements:
  * Python 3.10 or newer for the exact checks (standard library only).
  * A normal TeX Live or MiKTeX installation with pdfLaTeX, Latin Modern,
    AMS packages, mathtools, geometry, booktabs, array, enumitem, microtype,
    xurl, graphicx, xcolor and hyperref for rebuilding the papers.
  * Lean 4.35.0 for the optional finite formal certificate. It imports Std;
    neither Mathlib nor the large ProveIt development is required.
  * NumPy and Matplotlib only if regenerating the already supplied figure.

From the archive's top-level directory:

  make verify          # Three exact Python checks, no third-party packages
  make verify-lean     # Eleven finite Lean proofs and axiom printouts
  make papers          # Rebuild both PDFs; compile twice for references
  make figures         # Optional: regenerate plot PDF, PNG and CSV

Without make:

  python3 code/verify_graph_rank.py
  python3 code/verify_odd_field.py
  python3 checks/verify_prime_example.py

For Lean, enter formal/ and run lean K4Certificate.lean. The lean-toolchain
file selects leanprover/lean4:v4.35.0 when Elan is installed.

For each paper, enter papers/ and run pdflatex -halt-on-error <name>.tex
twice. The included figure means NumPy/Matplotlib are not needed to compile.

MANIFEST.sha256 records the delivered file contents. Regenerating figures
or PDFs may change their metadata even when their mathematical content is
identical. No network access is required for the exact Python verifications.
