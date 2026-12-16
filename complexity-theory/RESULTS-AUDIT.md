# Complexity theory · results audit

[Topic guide](README.md) · [Theorem overview](complexity-overview.tex) · [Exact checks](audit_checks.py)

**Read first.** The clearest new combined papers would pair the two sum-check notes (M1) and the two spectral-counting papers (M2). For ordinal arithmetic, study 45 already combines much of 43 and 44. Preserve every source version, proof and certificate.

**Correct before reuse.** Revisit the optimization certificate in 36 (E1), the full-cache read boundary in 18 (E2), the coin model in 35 (E3), and the pairing reduction in 42 (E13). I found no further pair of headline results that demonstrably contradict one another under identical hypotheses. There are false claims within individual manuscripts, missing hypotheses and incorrect proof steps. A failed proof step leaves the conclusion undecided unless a counterexample also hits the conclusion.

**Scope.** This review uses the 45 studies numbered in the overview at commit `6e54a49` plus the binary-logarithm supplement, denoted 39b. It uses the corrected version of 36. The earlier [equilibrium correction](models-and-reductions/tfnp_equilibria_oracle_lp/CORRECTION.md) is separate. The copy of study 08 in the references of 09 has identical extracted text on 16 pages despite different PDF bytes. It is a reference copy.

Among 701 theorem, proposition, lemma and corollary environments, 35 pairs match after collapsing whitespace, including labels. One more matches after removing labels. M3 and D4 link both copies of all 36 pairs. Equivalent statements with different wording are considered separately.

The scan followed 111 LaTeX files, compared normalized text across 1,035 manuscript pairs, and checked candidate overlaps against statements and selected proofs. It also compared papers with different wording by their models, outputs, parameters and assumptions. The review did not verify every proof, formalization, implementation or claim of priority. Numbered source links give the study and exact line range. Log bases affect explicit constants, and polynomial input factors are understood in abbreviated running times.

**How to interpret the entries.** M entries are editorial recommendations. E entries distinguish statements, proof steps and source qualifications. D records shared mathematics, including credited reuse. S identifies precisely where the stronger result applies. N gives arguments derived during this review, conditional on the inputs identified there. None of those deductions has undergone independent peer review.

[Merge recommendations](#merge-recommendations) · [Errors and qualifications](#errors-and-qualifications) · [Repeated results](#repeated-results) · [Stronger results and limits](#stronger-results-and-limits) · [Deductions across papers](#deductions-across-papers) · [Study index](#study-index)

## Merge recommendations

- [M1](#m1) · Sum-check and unitarity
- [M2](#m2) · Projected counting and positive spectra
- [M3](#m3) · Ordinal arithmetic already has a combined edition
- [M4](#m4) · Group Fourier papers and the monograph
- [M5](#m5) · SAT, cyclic cores and contraction
- [M6](#m6) · Related papers that should stay independent

### M1

**Sum-check and unitarity**

**Best candidate for a single new paper.** Use study 38 for the main argument. Its two circuits give the same child information with different parents. Keep the two-qubit transcript from 37 as the opening example. The counterexamples answer different questions, so retain both.

Give the normalization and midpoint identity once. Then prove the equality-table lower bound over arbitrary fields and the parity-cut bound over the reals and complexes. Finish with the threshold-only and polynomial-readout variants, the causal-cone algorithm from 37, and the unresolved simulation question. State the error and readout models before each result. The cut argument limits a particular representation, without deciding the complexity of simulating all quantum circuits.

Sources [§37 · L56–82](models-and-reductions/unitarity-and-sumcheck/unitarity-and-sumcheck.tex#L56-L82) [§38 · L68–94](models-and-reductions/unitarity_and_sumcheck/unitarity_and_sumcheck.tex#L68-L94) [§37 · L141–155](models-and-reductions/unitarity-and-sumcheck/unitarity-and-sumcheck.tex#L141-L155) [§38 · L173–181](models-and-reductions/unitarity_and_sumcheck/unitarity_and_sumcheck.tex#L173-L181). See D1 for the common proof.

### M2

**Projected counting and positive spectra**

**A second strong merger, for 25 and 26.** Begin with a common theorem on nonnegative output masses. Recover the support and level frequencies by moments, then prove the sharp prefixes once. Give separate chapters for Boolean relations, circuit images and quantum measurements. Keep exact representation costs explicit when passing from integers to algebraic probabilities.

Use 25 for the sharper visible/hidden accounting, joint distributions, total variation and polynomial images. Retain 26's polynomial-space route, marginal measurements and hardness at two positive levels. Preserve both sets of tests. Keep 27 separate. Its decision and search oracles sample even when the spectrum is large and do not have to recover it.

Sources [§25 · L162–220](projected-counting/fiber_spectra/fiber_spectra.tex#L162-L220) [§25 · L699–711](projected-counting/fiber_spectra/fiber_spectra.tex#L699-L711) [§25 · L948–969](projected-counting/fiber_spectra/fiber_spectra.tex#L948-L969) [§26 · L129–166](projected-counting/spectral_counting/spectral_counting.tex#L129-L166) [§26 · L750–763](projected-counting/spectral_counting/spectral_counting.tex#L750-L763) [§27 · L103–121](projected-counting/perfect_projection/perfect_projection.tex#L103-L121). See D2 and S4.

### M3

**Ordinal arithmetic already has a combined edition**

**Adopt 45 as the default reading copy.** A fresh merger would repeat the consolidation. The comparison found 12 labelled statements from 43 and 18 from 44 reproduced in 45, including propositions, lemmas and corollaries. It compares statement text including the label after collapsing whitespace, without comparing the proofs. The sets are disjoint. A further polynomial precision proposition matches once the changed label is ignored, bringing the total for ordinal arithmetic to 31.

Keep 43 for its explicit equivalence with linear-time integer multiplication and the original space accounting. Keep 44 as the shorter treatment of acceleration. A useful addition to a future edition of 45 would be a crosswalk to those two versions and an explicit statement of the equivalence from 43.

Examples include 43 Theorems 6.2 and 7.1 becoming 45 Theorems 4.3 and 5.1, and 44 Theorems 7.2 and 11.1 becoming 45 Theorems 9.3 and 12.1. Sources [§43 · L676–687](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L676-L687) [§43 · L752–760](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L752-L760) [§45 · L933–941](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L933-L941) [§43 · L854–863](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L854-L863) [§45 · L1067–1076](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L1067-L1076) [§44 · L1124–1133](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1124-L1133) [§45 · L2082–2091](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2082-L2091) [§44 · L1741–1752](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1741-L1752) [§45 · L2704–2715](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2704-L2715).

**Text matches by source line.** Select either reference to inspect the matching statement.

- Comparison with rewind · [§43 · L253–256](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L253-L256) · [§45 · L376–379](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L376-L379)
- Limit power · [§43 · L502–505](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L502-L505) · [§45 · L644–647](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L644-L647)
- Dependence on the finite tail · [§43 · L730–745](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L730-L745) · [§45 · L911–926](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L911-L926)
- Total budget · [§43 · L752–755](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L752-L755) · [§45 · L933–936](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L933-L936)
- Separate power budgets · [§43 · L782–792](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L782-L792) · [§45 · L964–974](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L964-L974)
- Extremal pair · [§43 · L854–869](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L854-L869) · [§45 · L1067–1082](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L1067-L1082)
- Attaining the copying bound · [§43 · L955–963](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L955-L963) · [§45 · L1169–1177](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L1169-L1177)
- Finite maximization · [§43 · L991–1001](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L991-L1001) · [§45 · L1205–1215](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L1205-L1215)
- Enumeration by code length · [§43 · L1102–1112](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L1102-L1112) · [§45 · L1318–1328](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L1318-L1328)
- Leading constant · [§43 · L1208–1215](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L1208-L1215) · [§45 · L1425–1432](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L1425-L1432)
- Discrete correction · [§43 · L1241–1246](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L1241-L1246) · [§45 · L1459–1464](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L1459-L1464)
- Recognition and indexing · [§43 · L1585–1591](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L1585-L1591) · [§45 · L2797–2803](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2797-L2803)
- From rational algorithms to small integer matrices · [§44 · L332–337](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L332-L337) · [§45 · L2295–2300](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2295-L2300)
- The exponent for a bounded answer · [§44 · L435–447](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L435-L447) · [§45 · L837–849](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L837-L849)
- Monotone cuts · [§44 · L736–742](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L736-L742) · [§45 · L1510–1516](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L1510-L1516)
- Cumulative length · [§44 · L817–825](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L817-L825) · [§45 · L1738–1746](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L1738-L1746)
- Windows · [§44 · L872–886](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L872-L886) · [§45 · L1794–1808](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L1794-L1808)
- All crossing counts · [§44 · L913–918](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L913-L918) · [§45 · L1835–1840](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L1835-L1840)
- Six candidate intervals · [§44 · L1085–1093](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1085-L1093) · [§45 · L2043–2051](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2043-L2051)
- Indexed symbol · [§44 · L1124–1129](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1124-L1129) · [§45 · L2082–2087](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2082-L2087)
- Sum and product lengths · [§44 · L1194–1202](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1194-L1202) · [§45 · L1562–1570](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L1562-L1570)
- A polynomial precision bound (label changed) · [§44 · L1236–1245](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1236-L1245) · [§45 · L1605–1614](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L1605-L1614)
- Carries as comparisons · [§44 · L1333–1342](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1333-L1342) · [§45 · L2208–2217](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2208-L2217)
- Ordered pairs by color · [§44 · L1384–1392](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1384-L1392) · [§45 · L2343–2351](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2343-L2351)
- Length of every cross product · [§44 · L1434–1438](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1434-L1438) · [§45 · L2394–2398](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2394-L2398)
- All product lengths · [§44 · L1455–1463](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1455-L1463) · [§45 · L2415–2423](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2415-L2423)
- Length tables on the word RAM · [§44 · L1497–1515](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1497-L1515) · [§45 · L2457–2475](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2457-L2475)
- Dominance from ordinal lengths · [§44 · L1575–1581](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1575-L1581) · [§45 · L2536–2542](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2536-L2542)
- Formal version · [§44 · L1640–1646](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1640-L1646) · [§45 · L2602–2608](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2602-L2608)
- Equivalence up to logarithmic factors · [§44 · L1663–1668](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1663-L1668) · [§45 · L2625–2630](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2625-L2630)
- Ordered matrix multiplication · [§44 · L1741–1746](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1741-L1746) · [§45 · L2704–2709](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2704-L2709)

### M4

**Group Fourier papers and the monograph**

**Combine selected sections.** In a unified Fourier treatment, use 08 as the base and 11 for the principal batch lower bound. Keep the polynomial-batch proof as an alternative if its shorter argument is useful. Keep 09 as the companion on the Lie-type construction. Its triangular-cell analysis deserves a separate presentation.

For algebra multiplication, consolidate the Wedderburn and subgroup results of 07 and chapter 2 of 42. Use the scalar restriction and right-hand kernel from 07, the subgroup estimate from 08 and the Hecke corner from 42. Keep the field, twist, uniformity and basis hypotheses visible throughout. Wait for the repairs in E4 and E7–E9 before relying on the consolidated proof.

Sources [§08 · L115–127](fourier-algorithms/complexity_results/finite_group_fft.tex#L115-L127) [§11 · L82–111](fourier-algorithms/fourier_extensions/unrestricted_batches.tex#L82-L111) [§09 · L107–131](fourier-algorithms/fourier_extensions/bruhat_fft.tex#L107-L131) [§07 · L125–150](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex#L125-L150) [§42 · L239–248](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L239-L248). See D3 and N1.

### M5

**SAT, cyclic cores and contraction**

**One shared chapter would help.** Start with the general contraction theorem and block parameter in 19. Give 21's signed-weight model and 22's two-sided finite-state compiler their own sections. Use 20's cycle compression as a worked comparison. Distinguish streamed space, stored tables and explicit finite certificates in the results table.

Retain 22 as a separate compiler paper that cites the shared comparison. Keep the original papers and their numerical certificates separately traceable. The stronger runtime bounds alone do not reproduce the contraction schedules, verified finite inequalities, or all the different encodings. See S1, S2 and N3.

Sources [§19 · L157–174](sat/subexponential_sat/subexponential_sat.tex#L157-L174) [§20 · L164–190](sat/subexponential_sat_cycles/subexponential_sat_cycles.tex#L164-L190) [§21 · L87–109](sat/sat_cyclic_core/paper.tex#L87-L109) [§22 · sections/compiler L131–151](sat/subexponential_sat_progress/sections/compiler.tex#L131-L151).

### M6

**Related papers that should stay independent**

**Prefer cross-references for the remaining overlaps.** Keep 01 as an alternative derivation pending repairs to 02. The shared arithmetic lower-bound input of 03 and 04 leads to different reductions. The interval bounds of 05 and 06 share one upper-bound problem. The rest of 05 has parameter-sensitive lower bounds. The strongest links between 10 and 16 concern a few specializations.

The tensor and I/O papers charge different resources. Sharing a rectangular exponent does not combine a one-shot algorithm, an asymptotic rank calculation and a bound on transfers. For 28 and 31, write the vertex-cover routine, precision argument and indexing once, then keep the distinct graph applications in separate papers. The other graph papers likewise have different size parameters and outputs. Cite the strongest applicable theorem in each regime. Keep the binary-logarithm supplement as an alternative proof, and the shared Gaussian estimates of 40 and 41 as credited tools. D4 and S3–S9 identify the boundaries.

Sources [§03 · L129–146](circuits/vandermonde/vandermonde.tex#L129-L146) [§04 · L132–143](circuits/boundary_spins/boundary_spins.tex#L132-L143) [§05 · L116–125](circuits/box_circuits/box_circuits.tex#L116-L125) [§06 · L132–134](fourier-algorithms/fourier_depth/fourier_depth.tex#L132-L134) [§12 · L238–244](fourier-algorithms/complexity_results/matrix_batches.tex#L238-L244) [§18 · L270–277](tensors/euclidean_io_complexity/euclidean_io_complexity.tex#L270-L277) [§41 · L890–893](computational-number-theory/exact_lattice_count/exact_lattice_count.tex#L890-L893).

## Errors and qualifications

- [E1](#e1) · An unbounded LP with no extreme recession ray
- [E2](#e2) · A full-block read makes multiplication impossible at the cache boundary
- [E3](#e3) · The automata compiler needs a coin model
- [E4](#e4) · The Fourier quotient loses a factor, and a series estimate fails
- [E5](#e5) · Two failures in the Boolean arithmetic construction
- [E6](#e6) · A boxed I/O estimate omits the input scan
- [E7](#e7) · Restriction of scalars over a small finite field
- [E8](#e8) · The convolution restriction uses the wrong side
- [E9](#e9) · The rank-one group transform omits the triangular cell
- [E10](#e10) · The least prime nonresidue can be two
- [E11](#e11) · A nonzero quotient class need not generate the quotient
- [E12](#e12) · Commuting matrices can generate an algebra larger than the matrix size
- [E13](#e13) · The proposed elliptic-curve pairing can erase every large-order test
- [E14](#e14) · The imported contraction theorem has a precision limit
- [E15](#e15) · Split partitions can outnumber deletion sets
- [E16](#e16) · Four smaller qualifications worth retaining

### E1

**An unbounded LP with no extreme recession ray**

**Theorem 1.4(2)(ii) fails as stated, even with rational data.** Take the half-plane P = {(x,y) ∣ x ≤ 1} in two dimensions, no added constraints, and maximize y. A single comparison gives a separation oracle. The recession cone is {(u,v) ∣ u ≤ 0}. It contains a whole vertical line. Any candidate on that line can be split as 2r + (−r). A vector with u < 0 splits as (u,v−1) + (0,1). Thus no nonzero ray is extreme. The required certificate does not exist.

Maximizing x on the same half-plane also supplies just one active facet, so part (i) cannot demand two distinct active rows. The proof mentions lineality, yet Case B still requires an extreme ray in the original space. Allow an improving integer recession direction, handle lineality separately, and require **at most** n active rows with any necessary affine-hull equations. The general algorithm and oracle guarantees still need verification with those outputs. The earlier equilibrium correction did not touch this theorem.

Sources [§36 · L200–214](models-and-reductions/tfnp_equilibria_oracle_lp/tfnp_equilibria_oracle_lp_corrected.tex#L200-L214) [§36 · L851–853](models-and-reductions/tfnp_equilibria_oracle_lp/tfnp_equilibria_oracle_lp_corrected.tex#L851-L853) [§36 · L869–872](models-and-reductions/tfnp_equilibria_oracle_lp/tfnp_equilibria_oracle_lp_corrected.tex#L869-L872).

### E2

**A full-block read makes multiplication impossible at the cache boundary**

**Theorem 2.5(2) needs a memory restriction.** The model permits B = M. A read replaces all M cache coordinates and a write uses only current cache coordinates. By induction every stored block depends on at most one original input block. With B = M = 1, the two factors of a scalar product start in distinct blocks. No sequence of these operations computes their product. The same obstruction affects arbitrarily large products.

Part (1) explicitly requires M ≥ 3B. State the memory slack or extra registers needed by part (2) too. Separately, the proof at line 525 applies an asymptotic-rank formula to a finite heterogeneous batch. It still needs a uniform construction with the linear combinations and data movement charged. Study 12 makes the distinction between a fixed decomposition and powers of it explicit.

Sources [§18 · L193–200](tensors/euclidean_io_complexity/euclidean_io_complexity.tex#L193-L200) [§18 · L502–510](tensors/euclidean_io_complexity/euclidean_io_complexity.tex#L502-L510) [§18 · L525](tensors/euclidean_io_complexity/euclidean_io_complexity.tex#L525) [§12 · L168–176](fourier-algorithms/complexity_results/matrix_batches.tex#L168-L176) [§12 · L238–244](fourier-algorithms/complexity_results/matrix_batches.tex#L238-L244).

### E3

**The automata compiler needs a coin model**

**Theorem 1.2(3) fails under unrestricted real probabilities.** The definition imposes a time bound but leaves the probabilities of the multihead machine unrestricted. The proof assumes a binary random-tape simulation. The preceding part explicitly admits arbitrary reals.

To see the difference, encode undecidable bits aⱼ in a fixed coin bias α = Σ aⱼ 4⁻ʲ for j ≥ 1. On unary length n = 4ʲ, estimate α with 100n² independent flips. The variance of n times the sample mean is at most 1/400, so the probability of an error ≥ 1/8 is at most 0.16. The fractional part of nα is at most 1/3. Rounding to the nearest integer and taking the result modulo four gives aⱼ on the good event. Reject other lengths. Constantly many heads hold the fixed number of polynomially bounded counters in base n+1 using polynomial time. This would recognize an undecidable language.

Specify fair or fixed dyadic coins, or give an effective approximation and error analysis. The fair-coin implication at the end of the theorem avoids this counterexample. Also clarify that the exponential binary nondeterministic lower bound in part (1)(ii) concerns the **complement**. The positive language has a small automaton in Theorem 1.1.

Sources [§35 · L119–130](models-and-reductions/automata_logspace_nc_pit/automata_logspace_nc_pit.tex#L119-L130) [§35 · L149–158](models-and-reductions/automata_logspace_nc_pit/automata_logspace_nc_pit.tex#L149-L158) [§35 · L223](models-and-reductions/automata_logspace_nc_pit/automata_logspace_nc_pit.tex#L223) [§35 · L453–465](models-and-reductions/automata_logspace_nc_pit/automata_logspace_nc_pit.tex#L453-L465).

### E4

**The Fourier quotient loses a factor, and a series estimate fails**

**Theorem 1.3's projection keeps only L rows**, where L is the order of the abelianization. The restriction gives Ω(JL√log L). At L = N^δ with 0 < δ < 1 this is short of the claimed Ω(√δ JN√log N) by a polynomial factor. Study 11 supplies the conclusion over the complex numbers. Extending the argument to the other fields still requires justification.

For the iterated wreath group Pₘ the abelianization has size 2ᵐ, since each swap identifies the two copies in the abelianization and adds a factor of two. The much larger elementary abelian base subgroup is different. Also 2r₂ = 5/8 is an equality. The first two terms of the proposed upper series already give (5/8 + (5/8)²)/2 = 65/128 > 0.45. Correct the constant and check how the Clifford steps are replicated. Study 08 gives the complex solvable upper bound independently.

In Proposition 4.4(b), a cyclic subgroup of order r ≥ 8 supplies √log r. This cannot alone imply √log |A| uniformly. Take A = C₈ × C₂ᵏ in characteristic two. Keep the volume assumption or supply another construction. Part (a) is the one used in N1.

Sources [§07 · L165–167](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex#L165-L167) [§07 · L345–347](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex#L345-L347) [§07 · L369](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex#L369) [§07 · L500–510](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex#L500-L510) [§08 · L115–127](fourier-algorithms/complexity_results/finite_group_fft.tex#L115-L127) [§11 · L82–91](fourier-algorithms/fourier_extensions/unrestricted_batches.tex#L82-L91).

### E5

**Two failures in the Boolean arithmetic construction**

**Theorem 1.2(2), Regime B.** At n = 1024 and p = 41, the packing has b = 6, r = 11 and w = 17. Take both inputs equal to 40 times the sum of T^(11u) for 0 ≤ u ≤ 81. The coefficient of Y⁰Z⁸¹ is 82 × 1600 = 131,200, larger than 2¹⁷. The digit is 128, which is 5 modulo 41, while the correct residue is zero. It also carries into the next digit. Counting contributions from the inner coordinate alone misses the outer convolution.

**Theorem 1.2(1).** At y = 3/4 and t = 3, the stated precision forces z = q/2¹². Then |1−yz| = |2¹⁴−3q|/2¹⁴ ≥ 2⁻¹⁴, exceeding the claimed 2⁻¹⁶. Increase precision or weaken the invariant and account for the truncation of y. Both counterexamples concern proof steps. The arithmetic circuits of 06 offer an alternative for small coefficients, with a separate uniformity obligation.

Sources [§02 · L500](circuits/boolean_arithmetic_network_coding/boolean_arithmetic_network_coding.tex#L500) [§02 · L513](circuits/boolean_arithmetic_network_coding/boolean_arithmetic_network_coding.tex#L513) [§06 · L123–130](fourier-algorithms/fourier_depth/fourier_depth.tex#L123-L130).

### E6

**A boxed I/O estimate omits the input scan**

**The takeaway after Theorem 2.5 contradicts Theorem 2.4(2).** Take A = K = t, C = B = 1 and M = t². Then AK ≤ 3M. The box predicts Θ(t) transfers, even though the input and output scan costs at least t² + 2t. Fitting an operand in cache does not make it resident at the start. Retain the AK term and the block-rounding allowance in line 510. This issue survives even with ample extra memory.

Sources [§18 · L450–454](tensors/euclidean_io_complexity/euclidean_io_complexity.tex#L450-L454) [§18 · L510](tensors/euclidean_io_complexity/euclidean_io_complexity.tex#L510) [§18 · L535](tensors/euclidean_io_complexity/euclidean_io_complexity.tex#L535).

### E7

**Restriction of scalars over a small finite field**

**Theorem 2.1(a) of 42 uses a false upper bound of 2m−1.** For K = 𝔽₂ and G = C₇, adjoining a primitive seventh root gives 𝔽₈, of degree m = 3. A rank-five decomposition of extension multiplication would need at least three surviving terms for each of seven nonzero first inputs, since multiplication by such an input has rank three. Each binary linear form is nonzero on at most four inputs. This requires 21 incidences but allows only 20.

Use the elementary m² bound from 07. This fixed factor disappears after taking roots of tensor powers, so this step of the asymptotic-rank argument is repairable.

Sources [§42 · L252](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L252) [§07 · L245–257](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex#L245-L257).

### E8

**The convolution restriction uses the wrong side**

**Theorem 2.2(b) of 42 puts the subgroup factor on the left of a left coset.** In S₃ let A be generated by (12) and g = (13). Then (12)g is outside gA. Even for a normal subgroup the proposed products share their first input, so independence of the bilinear inputs does not follow.

Use 07 Proposition 4.4(a). Fix the right input to the subgroup chirp and let the independent data vary on the left cosets. The resulting maps are independent linear transforms. N1 strengthens the conclusion using this version.

Sources [§42 · L283](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L283) [§07 · L350–358](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex#L350-L358).

### E9

**The rank-one group transform omits the triangular cell**

**Theorem 2.3(a) of 42 computes only the c ≠ 0 contribution in its displayed construction.** Put all input mass at the identity in SL₂. Every displayed c ≠ 0 table vanishes, but each transform block should be an identity matrix. Study 09 explicitly includes the triangular contribution.

The field hypothesis needs attention too. Splitting the ambient group does not guarantee the roots needed by each subgroup transform. The rationals split SL₂(𝔽₂) ≅ S₃, yet do not contain a primitive cube root for its order-three torus. The complex existence theorem in 09 leaves field descent and uniform construction as separate obligations.

Sources [§42 · L288–295](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L288-L295) [§42 · L301–312](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L301-L312) [§09 · L241–247](fourier-algorithms/fourier_extensions/bruhat_fft.tex#L241-L247) [§09 · L353–359](fourier-algorithms/fourier_extensions/bruhat_fft.tex#L353-L359) [§09 · L429–435](fourier-algorithms/fourier_extensions/bruhat_fft.tex#L429-L435).

### E10

**The least prime nonresidue can be two**

**Theorem 3.1(b) searches only odd primes.** Modulo 5 the nonzero squares are 1 and 4. The least prime nonresidue is 2, whereas the first odd one is 3. At p = 3 the stated upper bound 2(ln 3)² is already smaller than 3. Test 2 first.

In part (a) the displayed factor (log n)^(α−1) tends to zero only for α < 1. Choose 1/2 < α < 1 to infer the little-o statement. This preserves the intended asymptotic conclusion.

Sources [§42 · L328–335](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L328-L335) [§42 · L344–348](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L344-L348).

### E11

**A nonzero quotient class need not generate the quotient**

**Theorem 4.1, Step 1 of 42.** The quotient E₁(k)/φE(k) is cyclic of even order d > 2. An allowed nonzero class of order two makes the Frobenius displacement πP−P have order two. Thus π²P = P, and the degree of x(P) is at most two. The proof requires degree d.

Choose a generator of the quotient and relabel Q as πP−P, as in the construction in 39. This fixes the selection step. The remaining small-characteristic generalization still requires its own proof.

Sources [§42 · L385–387](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L385-L387) [§39 · parameters L139–158](discrete-logarithms/binary-logarithms/paper/parameters.tex#L139-L158).

### E12

**Commuting matrices can generate an algebra larger than the matrix size**

**Theorem 5.1(b).** Take the four invertible matrices I + Eᵢⱼ with i in {1,2} and j in {3,4}. The four matrix units have pairwise zero products. The generated unital algebra has basis I and those four units, hence dimension five at matrix size four.

Use m² for the ambient algebra. A separate bound by m for the sum of residue-field degrees follows by decomposing the faithful module with the primitive idempotents. Each nonzero summand has at least one simple factor of the corresponding residue degree. Recheck the cost accounting with these distinct quantities.

Source [§42 · L421–428](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L421-L428).

### E13

**The proposed elliptic-curve pairing can erase every large-order test**

**High priority. Theorem 5.3(a) moves from a prime-level argument to a pairing at the surviving group order.** Consider E given by y²+y = x³ over 𝔽₂. Its negation sends y to y+1, so it has no nontrivial geometric 2-torsion. The tangent has slope x², and the third intersection is (x⁴,y⁴). Thus fourth-power Frobenius is [−2]. For even k, put t = 2ᵏ−1 and q = 4ᵏ. The rational group is E[t], of order t² and exponent t.

The cutoff in the paper is bounded at fixed characteristic. Choose an odd prime ℓ above it and take k = ℓ−1. Then ℓ divides t. Write r > 1 for the factor of t remaining after stripping small primes. The paper's surviving order is r². Every projected point and every endomorphic image used in the tests is killed by r. Write two such points as [r]X and [r]Y with X,Y in E[r²]. By bilinearity,

**e([r]X,[r]Y) = e(X,Y)^(r²) = 1**, where e denotes the Weil pairing at level r².

Thus all the proposed large-part tests are trivial even for a nonzero point. The proof needs a pairing level or dual points that separate the actual subgroup. This defeats the stated reduction. It supplies no lower bound against other algorithms.

In **5.3(b)(ii)** the same family has genus one, embedding parameter one and rational t-torsion. The exponent t divides q−1. The prime-to-characteristic order M = t² need not. Since q = (1+t)², we have qᶜ ≡ 1+2ct modulo t². The usual reduction exponent (qᶜ−1)/M is integral exactly when t divides c. The bounded extension mentioned for point spanning cannot fix this mismatch. An exponent-based argument would need a new justification.

Sources [§42 · L445–456](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L445-L456). See also [Sutherland on Frobenius and rational points](https://math.mit.edu/classes/18.783/2022/LectureNotes7.pdf) and [the Weil pairing, Theorem 23.29](https://math.mit.edu/classes/18.783/2022/LectureNotes23.pdf#page=13).

### E14

**The imported contraction theorem has a precision limit**

**Theorem 2.1 in both 28 and 31 allows arbitrary W-bit residues with a cost exponential only in the wire parameter.** The cited [OpenAI statement](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L11-L45) assumes a bipartite graph and initial precision and truncation linear in the size parameter. Even a small network may have very large weights. Enlarging the size parameter to W changes the claimed time bound.

One repair uses 21 Theorem 2.3. Factor isolates, subdivide every wire by a Boolean equality node, lift entries to integers between 0 and 2^W−1, contract exactly, then reduce. The graph becomes bipartite, the degree stays bounded and the wire count doubles. Handle small sizes directly. Study 19 Theorem 4.1 is another route. Study 29 Lemma 8.1 gives a reconstruction argument for long entries under its stated restrictions. State which additional result is used. The unweighted formula route is independent.

Study 31 Remark 2.2 also says the Lean result lacks polynomial space. The [pinned formalization description](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/378.md#L6-L13) explicitly bounds visited tape cells polynomially. Its fixed-width CNF exponent contains (log log n)² in total. That formalization does not establish this full contraction interface.

Sources [§28 · L163–176](graph-algorithms/bounded_degree_counts/bounded_degree_counts.tex#L163-L176) [§31 · L209–222](graph-algorithms/split_polar_counts/split_polar_counts.tex#L209-L222) [§21 · L87–92](sat/sat_cyclic_core/paper.tex#L87-L92) [§19 · L552–570](sat/subexponential_sat/subexponential_sat.tex#L552-L570) [§29 · L905–927](graph-algorithms/feedback_sets/feedback_sets.tex#L905-L927) [§34 · L267–274](graph-algorithms/dense_counts/dense_counts.tex#L267-L274).

### E15

**Split partitions can outnumber deletion sets**

**Study 31, Lemma 5.1.** Its coefficient estimate counts at most one partition per deleted set. Take an active four-cycle with every vertex eligible for either side, threshold 3, budget 4 and both unary weights 7 at every vertex. This is a permissible modulator leaf. Deleting one vertex leaves a three-vertex path with three valid ordered clique/independent partitions. The coefficient is 12 × 7⁴ = 28,812, exceeding the printed bound 4 × 8⁴ = 16,384.

This example refutes the intermediate inequality. It does not overflow the proposed word size in this instance. A safe proof uses at most 3ᵐ active states and W = m(B+2)+4 for m active vertices. Also explicitly carry the forced weight product and deleted-count shift into each leaf sum. The companion solver already multiplies by the prefix weight.

Sources [§31 · L425–436](graph-algorithms/split_polar_counts/split_polar_counts.tex#L425-L436) [§31 · L462–474](graph-algorithms/split_polar_counts/split_polar_counts.tex#L462-L474) [§31 · L481–490](graph-algorithms/split_polar_counts/split_polar_counts.tex#L481-L490) [§31 · L504](graph-algorithms/split_polar_counts/split_polar_counts.tex#L504) [§31 · solvers.py L505–511](graph-algorithms/split_polar_counts/solvers.py#L505-L511) [§28 · L401](graph-algorithms/bounded_degree_counts/bounded_degree_counts.tex#L401).

### E16

**Four smaller qualifications worth retaining**

**Rank-profile savings.** The two examples of a 1/8 saving in 17 are correct. If “up to” is meant as an optimum, its own formula gives a larger one. In the square curved region 1/2 ≤ ρ ≤ 1 the exponent saved is 1−3ρ/4−1/(4ρ). It peaks at ρ = 1/√3 with value 1−√3/2 ≈ 0.133975. Also distinguish an arbitrarily small fixed exponent loss from a polylogarithmic factor. [§17 · L119–126](tensors/matrix_decompositions_pseudoinverse/matrix_decompositions_pseudoinverse.tex#L119-L126) [§17 · L145–146](tensors/matrix_decompositions_pseudoinverse/matrix_decompositions_pseudoinverse.tex#L145-L146).

**Computability.** Study 31 uses the first t with δ(t) ≥ 2r. For computable real values an exact comparison at equality need not be decidable. It suffices to search for any t whose approximation with error at most 1/4 exceeds 2r+1/4. Unboundedness guarantees termination and monotonicity handles later arguments. [§31 · L568–576](graph-algorithms/split_polar_counts/split_polar_counts.tex#L568-L576).

**Encoding.** Lemma 3.3 in 35 requires a faithful encoding. Equality of image languages alone permits sending every letter to 0. Identity words of every length then give the entire unary image while the block length is one. State injectivity or the membership biconditional explicitly. [§35 · L368–382](models-and-reductions/automata_logspace_nc_pit/automata_logspace_nc_pit.tex#L368-L382).

**Reference.** The elliptic-net gate invoked by 42 Theorem 5.2 is Proposition 3.2 in 40. Its Theorem 1.2 is the single-generator time bound. Verify the point and annihilation hypotheses when extending the gate to rank three, including trivial generators. [§42 · L437](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L437) [§40 · nets L115–121](discrete-logarithms/hexagon-source/nets.tex#L115-L121) [§40 · introduction L19–23](discrete-logarithms/hexagon-source/introduction.tex#L19-L23).

## Repeated results

- [D1](#d1) · The same parity experiment and dimension bound
- [D2](#d2) · The same projector, moment limits and Boolean image algorithm
- [D3](#d3) · The ordinary group-algebra law appears several times
- [D4](#d4) · Credited reuse in the logarithm and lattice papers

### D1

**The same parity experiment and dimension bound**

**Theorem 2 in each paper.** Both prepare x with n reversible slots, then selectively apply n controlled flips according to y. The acceptance matrix is the parity of the inner product. Converting to signs gives a Hadamard matrix. The same rank argument forces dimension at least (1−4ε²)2ⁿ−1 for uniform additive error ε < 1/2. Study 38 explicitly includes complex readouts.

The exact identity-table test, midpoint identity and several consequences for readout models overlap too. The examples concerning recovery of a parent message differ. See M1 for a combined outline.

Sources [§37 · L98–105](models-and-reductions/unitarity-and-sumcheck/unitarity-and-sumcheck.tex#L98-L105) [§37 · L110–138](models-and-reductions/unitarity-and-sumcheck/unitarity-and-sumcheck.tex#L110-L138) [§38 · L96–109](models-and-reductions/unitarity_and_sumcheck/unitarity_and_sumcheck.tex#L96-L109) [§38 · L140–171](models-and-reductions/unitarity_and_sumcheck/unitarity_and_sumcheck.tex#L140-L171).

### D2

**The same projector, moment limits and Boolean image algorithm**

Theorem 3.3 of 25 and Theorem 3.2 of 26 recover the same support polynomial on integer fibers. If Q has the D distinct positive levels as its roots, the degree-at-most-D polynomial that vanishes at zero and equals one on all those levels is uniquely 1−Q(z)/Q(0). The Gram-matrix formula in 26 implements that interpolation. Its nonnegative real version also handles measurement probabilities.

Theorems 7.2–7.3 of 25 and Proposition 10.1 of 26 use the same even/odd binomial histograms for the lower bounds. The common sharp thresholds for consecutive positive moments are 2D given a bound D, and 2D+1 to certify completeness without that promise. These are information bounds for a specified observation model. The classical circuit-image algorithms also share the replication budget and time order.

Sources [§25 · L401–428](projected-counting/fiber_spectra/fiber_spectra.tex#L401-L428) [§26 · L335–363](projected-counting/spectral_counting/spectral_counting.tex#L335-L363) [§25 · L859–894](projected-counting/fiber_spectra/fiber_spectra.tex#L859-L894) [§26 · L942–966](projected-counting/spectral_counting/spectral_counting.tex#L942-L966) [§25 · L559–575](projected-counting/fiber_spectra/fiber_spectra.tex#L559-L575) [§26 · L129–146](projected-counting/spectral_counting/spectral_counting.tex#L129-L146).

### D3

**The ordinary group-algebra law appears several times**

Study 07 Theorem 1.1 and 42 Theorem 2.1(a) give the same ordinary semisimple rank formula J Σ dᵢ^(9/4), the geometric border lower bound and the nonscalar operation lower bound. They also state modular quotient lower bounds. Study 42 adds the Hecke corner. Its shorter proof has the flaw E7.

Theorem 15 of 13 recovers the split algebra formula by setting q = 1. The maximizing t is 1/2 since 2+t−t² increases up to that endpoint. In 12, square matrix blocks share a maximizer. The failure of additivity for batches of differently shaped rectangles therefore presents no contradiction.

The subgroup and convolution results of 07 recur in 42 Theorem 2.2. For one complex copy, 08 Theorem 17 removes the iterated logarithm and handles twists. See N1 for the inference to arbitrary nonmodular batches.

Sources [§07 · L125–150](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex#L125-L150) [§42 · L239–248](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L239-L248) [§42 · L259–271](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L259-L271) [§13 · L1360–1369](tensors/cuts_and_circuits/cuts_and_circuits.tex#L1360-L1369) [§12 · L238–244](fourier-algorithms/complexity_results/matrix_batches.tex#L238-L244) [§08 · L1032–1046](fourier-algorithms/complexity_results/finite_group_fft.tex#L1032-L1046).

### D4

**Credited reuse in the logarithm and lattice papers**

The two versions of study 39 have byte-identical interpolation sources. The supplement uses a vector-bundle argument for the proportionality step. Retain it as an alternative proof.

Study 41 credits 40 for the Gaussian machinery. Compare their Appendix A theorems on quadratic Gaussian sums, Lemma 6.1 of 40 with Lemma B.1 of 41 on common shell weights, and Lemma 9.2 of 40 with Lemma 5.1 of 41 on short boxes. The variants differ in hypotheses and space guarantees. The main polytope and discrete-logarithm applications are distinct.

Sources [§39 · interpolation L15–26](discrete-logarithms/binary-logarithms/paper/interpolation.tex#L15-L26) [§39b · interpolation L15–26](discrete-logarithms/binary-logarithms/paper/bundles/interpolation.tex#L15-L26) [§40 · gaussian L3–10](discrete-logarithms/hexagon-source/gaussian.tex#L3-L10) [§41 · L632–638](computational-number-theory/exact_lattice_count/exact_lattice_count.tex#L632-L638) [§40 · shells L7–20](discrete-logarithms/hexagon-source/shells.tex#L7-L20) [§41 · L702–709](computational-number-theory/exact_lattice_count/exact_lattice_count.tex#L702-L709) [§40 · windows L20–27](discrete-logarithms/hexagon-source/windows.tex#L20-L27) [§41 · L428–436](computational-number-theory/exact_lattice_count/exact_lattice_count.tex#L428-L436) [§41 · L890–893](computational-number-theory/exact_lattice_count/exact_lattice_count.tex#L890-L893).

**Text matches by source line.** Select either reference to inspect the matching statement.

- Selected linear factors · [§39 · interpolation L15–26](discrete-logarithms/binary-logarithms/paper/interpolation.tex#L15-L26) · [§39b · interpolation L15–26](discrete-logarithms/binary-logarithms/paper/bundles/interpolation.tex#L15-L26)
- Interpolation · [§39 · interpolation L40–50](discrete-logarithms/binary-logarithms/paper/interpolation.tex#L40-L50) · [§39b · interpolation L40–50](discrete-logarithms/binary-logarithms/paper/bundles/interpolation.tex#L40-L50)
- A separate advice bound · [§39 · interpolation L286–289](discrete-logarithms/binary-logarithms/paper/interpolation.tex#L286-L289) · [§39b · interpolation L286–289](discrete-logarithms/binary-logarithms/paper/bundles/interpolation.tex#L286-L289)
- Lift of the residue · [§39 · parameters L39–43](discrete-logarithms/binary-logarithms/paper/parameters.tex#L39-L43) · [§39b · parameters L37–41](discrete-logarithms/binary-logarithms/paper/bundles/parameters.tex#L37-L41)
- Function on the elliptic curve · [§39 · circles L151–160](discrete-logarithms/binary-logarithms/paper/circles.tex#L151-L160) · [§39b · circles L125–134](discrete-logarithms/binary-logarithms/paper/bundles/circles.tex#L125-L134)

## Stronger results and limits

- [S1](#s1) · Cycle rank of a block gives a better SAT parameter
- [S2](#s2) · Contraction coefficients and the finite-state compiler
- [S3](#s3) · Fourier groups, batches and the basis quantifier
- [S4](#s4) · Projected formulas and uniform sampling
- [S5](#s5) · Boolean products, shifts and interval circuits
- [S6](#s6) · Supplied summaries and singular tensor maps
- [S7](#s7) · Tour totals, deletion kernels and graph parameters
- [S8](#s8) · Discrete logarithms in characteristic two
- [S9](#s9) · Ordinal queries, matrix batches and limits of comparison
- [S10](#s10) · Wide CNF, sparse failures and Weak ETH

### S1

**Cycle rank of a block gives a better SAT parameter**

On the same normalized incidence graph let b be the maximum cycle rank of a biconnected block, h the maximum over components after deleting bridges, β the sum over components, and L the number of literal occurrences. Then **b ≤ h ≤ β ≤ L**. Many four-cycles sharing a single articulation give b = 1 and h arbitrarily large. Disjoint four-cycles give h = 1 and β arbitrarily large.

For unweighted CNF, study 19 Theorem 1.2 allows arbitrary widths, exact counts, decisions and witnesses. Its exponent has the form (C+o(1))b/√log₂ b with C = 3.131 in polynomial space or 1.987 with tables. This improves the cycle-based bounds of 20 and the per-occurrence bounds of 22 on the CNF overlap. It removes the occurrence restriction in the polynomial-space cycle bound of 20. Study 21 already permits arbitrary signed weights on both outcomes of clauses and variables. N3 explains the weighted extension to b.

Sources [§19 · L132–139](sat/subexponential_sat/subexponential_sat.tex#L132-L139) [§19 · L157–174](sat/subexponential_sat/subexponential_sat.tex#L157-L174) [§20 · L177–207](sat/subexponential_sat_cycles/subexponential_sat_cycles.tex#L177-L207) [§20 · L1437–1457](sat/subexponential_sat_cycles/subexponential_sat_cycles.tex#L1437-L1457) [§21 · L95–109](sat/sat_cyclic_core/paper.tex#L95-L109) [§22 · sections/introduction L30–47](sat/subexponential_sat_progress/sections/introduction.tex#L30-L47).

### S2

**Contraction coefficients and the finite-state compiler**

For degree at most ⌈s^δ⌉, the two quadratic sums in 19 Theorem 4.1 are O(s^(1+δ)). Put ν = (1−δ)/2. At δ = 1/12 the polynomial-space coefficient is 3.131/√(11/12) < 3.271. This improves the time and space orders of 20 Theorem 1.1 and 22 Theorems 5.1 and 6.1 on their shared input class. The alternative precision analyses and numerical certificates remain useful.

For the two-sided compiler in 22 take the degree budget to be of order (log L)² when each state uses O(log L) bits. Its explicit wire formula gives s = L+o(L). Both quadratic sums are O(s polylog s), allowing ν = 1/2. Thus the 3.131 polynomial-space and 1.987 cached coefficients transfer to these finite-state constraints, under the respective imports of 19. This last step is a composition of the papers.

For integer entries, 34 Lemma 2.2 extends 23 Lemma 2.3 from O(s^(1/3)) to O(s^(2/3)) exceptional vertices. Study 21 Theorem 2.3 permits signed entries everywhere under its separate precision argument. Study 29 gives a useful two-stage reconstruction. See E14 for the source boundary.

Sources [§19 · L552–577](sat/subexponential_sat/subexponential_sat.tex#L552-L577) [§20 · L164–175](sat/subexponential_sat_cycles/subexponential_sat_cycles.tex#L164-L175) [§22 · sections/cached_schedule L45–59](sat/subexponential_sat_progress/sections/cached_schedule.tex#L45-L59) [§22 · sections/polynomial_space L31–44](sat/subexponential_sat_progress/sections/polynomial_space.tex#L31-L44) [§22 · sections/compiler L131–151](sat/subexponential_sat_progress/sections/compiler.tex#L131-L151) [§23 · L377–395](sat/layer_count/layer_count.tex#L377-L395) [§34 · L267–274](graph-algorithms/dense_counts/dense_counts.tex#L267-L274) [§21 · L87–92](sat/sat_cyclic_core/paper.tex#L87-L92) [§29 · L905–927](graph-algorithms/feedback_sets/feedback_sets.tex#L905-L927).

### S3

**Fourier groups, batches and the basis quantifier**

**Upper bounds.** Study 08 Theorem 1 covers all solvable groups over the complex numbers, including the supersolvable case asked about in 07. Study 09 Theorem 1 extends this to arbitrarily many bounded simple factors and PSL₂ factors, including SL₂ over finite fields as an input group. This answers the SL₂ question too. Growing symmetric groups are outside that fixed-bound statement.

**Lower bounds.** Study 11 Theorems 1–2 subsume 08 Theorem 13 at common order n, remove J ≤ nᴷ, and tolerate simultaneous low-rank and sparse corrections. The freedom to choose good bases in the upper bounds is consistent with the higher generic prescribed-basis lower bound of 08. The splitting-field and uniformity clauses of 42 are additional claims.

Sources [§07 · L533–538](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex#L533-L538) [§08 · L115–127](fourier-algorithms/complexity_results/finite_group_fft.tex#L115-L127) [§09 · L91–115](fourier-algorithms/fourier_extensions/bruhat_fft.tex#L91-L115) [§08 · L819–825](fourier-algorithms/complexity_results/finite_group_fft.tex#L819-L825) [§11 · L82–111](fourier-algorithms/fourier_extensions/unrestricted_batches.tex#L82-L111) [§08 · L921–939](fourier-algorithms/complexity_results/finite_group_fft.tex#L921-L939) [§42 · L288–295](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L288-L295).

### S4

**Projected formulas and uniform sampling**

For D distinct positive fiber sizes, let m₀ count visible-only clauses and m₁ those using hidden variables. Study 25 Theorem 1.2 charges m₀ + (2D+1)m₁ instead of (2D+1)(m₀+m₁) in 26 Theorem 1.3. Visible clauses need only one copy. The deduplication in 26 already suggests this saving.

When the sole task is one exact uniform draw from projected satisfying assignments, study 27 Theorem 10.1 avoids D entirely. This can be much better with many levels. It uses expected time and does not return the exact histogram. Study 25's indexing and study 26's quantum measurement results remain separate.

Sources [§25 · L162–177](projected-counting/fiber_spectra/fiber_spectra.tex#L162-L177) [§26 · L196–212](projected-counting/spectral_counting/spectral_counting.tex#L196-L212) [§26 · L410–438](projected-counting/spectral_counting/spectral_counting.tex#L410-L438) [§25 · L596–613](projected-counting/fiber_spectra/fiber_spectra.tex#L596-L613) [§27 · L454–471](projected-counting/perfect_projection/perfect_projection.tex#L454-L471).

### S5

**Boolean products, shifts and interval circuits**

Study 06 Theorem 1.1 supplies both alternative nonuniform upper-bound inputs of 01. Its bound has the form n√t exp(O((log log t)²)) with t = ⌈log n⌉, which is o(n t^(1/2+ε)) for every fixed ε > 0. Study 02 adds explicit Boolean depth, construction and degree-three networks with a one-shot linear code. The proof issues in E5 concern division and finite fields. Keep 01's independent implications and distinguish formal polynomial lower bounds from Boolean ones.

Study 06 Theorem 1.2 also improves the dimension-only interval, path and two-sparse bounds of 05, adding depth and fan-out control. The refined density bounds in 05 survive. Its Corollary 11.2 gives a sharper arithmetic bound for the special coordinatewise max/min convolution in 15 with no regular-language restriction or extra weights. It does not replace the general automaton method.

Sources [§05 · L265–271](circuits/box_circuits/box_circuits.tex#L265-L271) [§01 · L116–157](circuits/sqrtlog_package/paper.tex#L116-L157) [§01 · L297–311](circuits/sqrtlog_package/paper.tex#L297-L311) [§02 · L124–177](circuits/boolean_arithmetic_network_coding/boolean_arithmetic_network_coding.tex#L124-L177) [§06 · L123–134](fourier-algorithms/fourier_depth/fourier_depth.tex#L123-L134) [§05 · L116–125](circuits/box_circuits/box_circuits.tex#L116-L125) [§05 · L660–666](circuits/box_circuits/box_circuits.tex#L660-L666) [§15 · L1304–1321](tensors/local_bilinear/local_bilinear.tex#L1304-L1321).

### S6

**Supplied summaries and singular tensor maps**

In the acyclic zero-summary case of 10 Theorem 3.1, apply 16 Theorem 7.1. An invertible Fourier batch F has H projectively distinct columns. Repeating them according to the input groups gives exact cost E−H+C(F). This says more than the order bound in that case alone. It leaves the stored-summary and feedback models open to the arguments in 10.

In the reverse direction, 10 Theorem 8.4 adds robustness for the specified three-by-three rank-two Walsh family of 16. The rectangular classification of 10 Theorem A.2 covers the bounded-factor upper bound of 07 Proposition 5.2 and the fixed-square specialization of 16 Corollary 8.2. The elementary singular-factor argument in 16 uses fewer imports.

Sources [§16 · L729–736](tensors/singular_tensor_transforms/singular_tensor_transforms.tex#L729-L736) [§10 · L180–188](fourier-algorithms/summary_complexity/summary_complexity.tex#L180-L188) [§10 · L631–646](fourier-algorithms/summary_complexity/summary_complexity.tex#L631-L646) [§16 · L146–161](tensors/singular_tensor_transforms/singular_tensor_transforms.tex#L146-L161) [§10 · L814–824](fourier-algorithms/summary_complexity/summary_complexity.tex#L814-L824) [§07 · L459–466](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex#L459-L466) [§16 · L927–940](tensors/singular_tensor_transforms/singular_tensor_transforms.tex#L927-L940).

### S7

**Tour totals, deletion kernels and graph parameters**

**Tours.** On Toeplitz or finite-group costs with O(n) exceptions, 34 Theorem 10.1 improves 33 Theorem 1.1. It removes the log log n factor from the exponent, gives multiplicities as well as witnesses and uses polynomial input space excluding streamed output. Study 33 handles arbitrary digraphs, and its sparse histogram result has different cost assumptions. A k-vertex path witness in 32 need not be a Hamiltonian tour.

**Deletions.** The vertex-cover routine in 31 is a special case of 28 Theorem 1.2 with all allowed edge factors set to one. Use a shared description for that routine, with 29's long-entry accounting. Counting deletion to a forest through budget k in 29 and computing all pseudoforest coefficients by edge count in 30 are distinct tasks. A cycle alone separates the feasible sets.

Sources [§33 · L108–144](graph-algorithms/tour_spectra/tour_spectra.tex#L108-L144) [§33 · L856–870](graph-algorithms/tour_spectra/tour_spectra.tex#L856-L870) [§34 · L1371–1385](graph-algorithms/dense_counts/dense_counts.tex#L1371-L1385) [§32 · L86–109](graph-algorithms/long_paths/long_paths.tex#L86-L109) [§28 · L107–121](graph-algorithms/bounded_degree_counts/bounded_degree_counts.tex#L107-L121) [§31 · L369–390](graph-algorithms/split_polar_counts/split_polar_counts.tex#L369-L390) [§29 · L905–927](graph-algorithms/feedback_sets/feedback_sets.tex#L905-L927) [§30 · L826–850](graph-algorithms/pseudoforests/pseudoforests.tex#L826-L850).

### S8

**Discrete logarithms in characteristic two**

Study 39 Theorem 1.1 returns the order even on success and matches its supplement's soft n¹⁴ time and n⁹ space. Theorem 15.1 and Corollary 21.1 improve these to n^(9.661764+o(1)) time, rounded upward, and soft n^8.486 workspace, including preparation. This is faster at p = 2 than study 42 Theorem 4.1's claimed n^(12+o(1)). The latter covers general characteristic with polynomial dependence on p. Check E11 before relying on that extension.

Study 42 Theorem 5.2 would include the single-generator problem of 40 by taking one point and reading the least nonnegative representative from the solution coset. It invokes 40 and needs additional arguments. Treat it as a proposed extension. The primary binary-field and elliptic-curve logarithm problems have different groups.

Sources [§39 · L135–143](discrete-logarithms/binary-logarithms/paper/binary-logarithms.tex#L135-L143) [§39b · L112–120](discrete-logarithms/binary-logarithms/paper/bundles/binary-logarithms.tex#L112-L120) [§39 · adaptive L10–25](discrete-logarithms/binary-logarithms/paper/adaptive.tex#L10-L25) [§39 · projector L9–12](discrete-logarithms/binary-logarithms/paper/projector.tex#L9-L12) [§42 · L381–387](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L381-L387) [§40 · introduction L15–23](discrete-logarithms/hexagon-source/introduction.tex#L15-L23) [§42 · L433–437](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L433-L437).

### S9

**Ordinal queries, matrix batches and limits of comparison**

For infinite bases, the quadratic length and cubic indexed-symbol tape bounds in 43 improve to O(N log²(2+N)) in 44 and 45. This compares time. Keep 43's separate workspace statement. M3 lists the corresponding editions.

Study 12 Proposition 4 and 18 Imported Input 1.10 share a rectangular batch functional. Study 17 charges arithmetic, whereas 18 also measures block transfers. Their common square full-rank exponent does not determine I/O complexity. For a restricted class of nested sums, 13 Theorem 12 and Corollary 14 sharpen the stabilization result in 14 without its full scope. The thin-format bound of 14 Theorem 2 only reaches a ≤ 3/20 in shape (n,n,nᵃ), so it cannot replace the balanced three-leg input of 15.

Sources [§43 · L1282–1286](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L1282-L1286) [§43 · L1360–1366](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex#L1360-L1366) [§44 · L1124–1133](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex#L1124-L1133) [§45 · L1903–1913](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L1903-L1913) [§45 · L2082–2091](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L2082-L2091) [§12 · L238–244](fourier-algorithms/complexity_results/matrix_batches.tex#L238-L244) [§18 · L270–277](tensors/euclidean_io_complexity/euclidean_io_complexity.tex#L270-L277) [§17 · L129–146](tensors/matrix_decompositions_pseudoinverse/matrix_decompositions_pseudoinverse.tex#L129-L146) [§18 · L604–621](tensors/euclidean_io_complexity/euclidean_io_complexity.tex#L604-L621) [§13 · L1153–1166](tensors/cuts_and_circuits/cuts_and_circuits.tex#L1153-L1166) [§13 · L1323–1333](tensors/cuts_and_circuits/cuts_and_circuits.tex#L1323-L1333) [§14 · L999–1012](tensors/odd_tensor_rank/odd_tensor_rank.tex#L999-L1012) [§14 · L122–132](tensors/odd_tensor_rank/odd_tensor_rank.tex#L122-L132) [§15 · L353–363](tensors/local_bilinear/local_bilinear.tex#L353-L363).

### S10

**Wide CNF, sparse failures and Weak ETH**

Study 23 Corollary 1.3 permits arbitrary-width clauses at densities growing beyond linear. Corrected study 36 Proposition 2.5 covers the linear-density case by two counts and gives a better logarithmic factor there for the total count. Study 23 also returns counts by Hamming weight and gives polynomial space. Study 23 Theorem 9.1 broadens the interval construction of 24, while 24 retains a sharper fixed-arity guarantee for unrestricted clause density and its separate small hitting-set algorithm.

The unrestricted-width hardness implication in study 31 concerns **arbitrary numbers of clauses**. A linear-clause algorithm does not trigger it. Likewise n/√log n and n log log n/√log n both exceed n^(1−δ) asymptotically for each fixed δ > 0. These upper bounds are compatible with the variable-count Weak ETH used in 02 and 45. The previously withdrawn hypothesis in the original 36 is excluded from this audit.

Sources [§23 · L205–219](sat/layer_count/layer_count.tex#L205-L219) [§23 · L1274–1290](sat/layer_count/layer_count.tex#L1274-L1290) [§24 · L129–145](sat/sparse_outputs/sparse_outputs.tex#L129-L145) [§19 · L143–155](sat/subexponential_sat/subexponential_sat.tex#L143-L155) [§36 · L291–321](models-and-reductions/tfnp_equilibria_oracle_lp/tfnp_equilibria_oracle_lp_corrected.tex#L291-L321) [§31 · L168–179](graph-algorithms/split_polar_counts/split_polar_counts.tex#L168-L179) [§02 · L313–318](circuits/boolean_arithmetic_network_coding/boolean_arithmetic_network_coding.tex#L313-L318) [§45 · L320–327](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex#L320-L327).

## Deductions across papers

- [N1](#n1) · The logarithmic loss in group convolution can be removed
- [N2](#n2) · A narrow interval for the binary wreath-product exponent
- [N3](#n3) · Signed CNF counting with the smaller block parameter
- [N4](#n4) · Linear active incidence bound for fixed positive degree caps
- [N5](#n5) · Polynomial space for the pseudoforest polynomials
- [N6](#n6) · Counting sparse deletion patterns by entropy
- [N7](#n7) · Coloring with few dense outside profiles

### N1

**The logarithmic loss in group convolution can be removed**

**Answer to study 07's third open question.** Let N = |G|, b be the largest ordinary irreducible degree, W = Σ dᵢ^(9/4) and Φ = W/N. The coupling in 08 Theorem 17, specialized to the trivial twist, chooses irreducibles X,Y with the same Plancherel marginal and with dₓdᵧ ≥ b. Indeed, after choosing X, sample a constituent Y of X ⊗ V proportionally to its dimension times its multiplicity, with dim V = b. Tensor–Hom adjunction gives the marginal for Y. Averaging the arithmetic–geometric mean inequality for dₓ^(1/4) and dᵧ^(1/4) gives Φ ≥ b^(1/8).

[Cossey, Halasi, Maróti and Nguyen, Theorem 8](https://www.renyi.hu/~maroti/largest-character-degree7.pdf#page=3) then gives an abelian subgroup A with **[G:A] ≤ b⁸ ≤ Φ⁶⁴**. The exponent 64 suffices for the question about an absolute constant.

For Φ ≥ √log N, study 07 Theorem 1.1 supplies Ω(JW). Otherwise log |A| ≥ log N − 32 log log N, so Proposition 4.4(a) gives Ω(JN√log N). Combining with the rank bound gives **Ω(J(W + N√log N))** for binary division-free circuits in the nonmodular case, for arbitrary J. The subgroup argument uses ordinary characters. The circuit step works in each field where the stated nonmodular inputs of 07 hold. This avoids E8.

Sources [§07 · L536–538](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex#L536-L538) [§08 · L1056–1080](fourier-algorithms/complexity_results/finite_group_fft.tex#L1056-L1080) [§07 · L125–135](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex#L125-L135) [§07 · L341–368](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex#L341-L368) [§42 · L267–271](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex#L267-L271).

### N2

**A narrow interval for the binary wreath-product exponent**

Write Wₘ = Σ d^(9/4), Vₘ = Σ d^(9/2), rₘ = Vₘ/Wₘ² for Pₘ, and c = 2^(5/4). Here rₘ is local notation. The diagonal extensions and unordered off-diagonal pairs in 07 imply

**Wₘ₊₁ = cWₘ² − (c−2)Vₘ**, so 2Wₘ² ≤ Wₘ₊₁ ≤ cWₘ².

The same calculation for V gives Vₘ₊₁ ≤ 2^(7/2)Vₘ², hence rₘ₊₁ ≤ 2^(3/2)rₘ². The quantities (log₂ Wₘ+1)/2ᵐ and (log₂ Wₘ+5/4)/2ᵐ respectively increase and decrease to a common λ. Since Nₘ = 2^(2ᵐ−1), we have Wₘ = Θ(Nₘ^λ).

At m = 6 the exact degree histogram gives r₆ < 2 × 10⁻⁶. From that point the multiplier Wₘ₊₁/Wₘ² is at least c−(c−2)r₆. Bounding the fourth root of two and logarithms by rational intervals gives **1.08312986 < λ < 1.08312988**. The accompanying script checks both endpoints. This sharpens the 1.077 lower exponent. Under study 08 Theorem 17 for solvable groups, the one-copy complex convolution size is Nₘ^(λ+o(1)). This calculation uses the degree recurrence independently of the gate series in E4.

Sources [§07 · L165](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex#L165) [§07 · L487–494](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex#L487-L494) [§08 · L1032–1046](fourier-algorithms/complexity_results/finite_group_fft.tex#L1032-L1046).

### N3

**Signed CNF counting with the smaller block parameter**

Take the signed variable and clause weights of 21 Theorem 2.5. Use the block-cut construction in 19 Theorem 1.2. Attach each variable factor once at the root of its equality tree. For an articulation clause, compute its OR across blocks and put the weight for the resulting bit at the root in place of the hard acceptance test. Treat internal variables and clauses locally. This changes no independent wire choices and adds no cycles. Factor out unused variables and constant clauses separately.

Let B be the sum, over factors, of the bit bounds for their largest absolute values. The absolute sum is at most 2^(n+B). Compute the entire network modulo 2^(n+B+2) and recover the centered integer. Theorem 4.1 of 19 permits this polynomial precision. Its regrouping and block sizes are unchanged. Thus the **signed count** has the b-based costs of S1. Do not infer unsatisfiability from a vanishing signed count. Cancellation can occur.

Sources [§19 · L487–532](sat/subexponential_sat/subexponential_sat.tex#L487-L532) [§19 · L552–570](sat/subexponential_sat/subexponential_sat.tex#L552-L570) [§21 · L101–109](sat/sat_cyclic_core/paper.tex#L101-L109).

### N4

**Linear active incidence bound for fixed positive degree caps**

**Answer to the active-size question in study 28.** At a leaf, U denotes the undecided vertices, H the overloaded vertices, k′ the remaining budget and Δ the branching threshold. Assume a feasible completion S ⊆ U with |S| ≤ k′. Count oriented incidences (v,u) with v in H and u an undecided neighbor. Use the leaf inequalities of study 28.

1. Incidences starting in S contribute at most k′(Δ+r−1).
2. Among the rest, those ending in S contribute at most k′(Δ+r−1). Each undecided u has at most Δ+r′ᵤ−1 undecided neighbors and at most r−r′ᵤ locked neighbors.
3. Both ends of every remaining incidence are kept. Each v contributes at most r, giving at most r|H| incidences. The existing proof gives |H| ≤ k′(Δ+r).

Hence **the active incidence count is at most (r+2)k′(Δ+r)**. Reject any leaf exceeding that bound, even without knowing S. Every surviving leaf has at most |H|+|Eₐ꜀ₜ| active variables. The tensor and CNF encodings therefore have Oᵣ(kΔ) size for fixed r. No change to the disjoint branching is necessary.

Choose Δ of order (log k)^(1/4)√log log k. Both the branch term k log Δ/Δ and the contraction term kΔ/√log k give time **2^Oᵣ(k√log log k / (log k)^(1/4))** times input polynomials. The weighted route needs a valid arbitrary-precision input as in E14. The unweighted route can use the original clause counter. The script checks the incidence inequalities on five-vertex graphs with independent locks and cap one.

Sources [§28 · L277–285](graph-algorithms/bounded_degree_counts/bounded_degree_counts.tex#L277-L285) [§28 · L311–334](graph-algorithms/bounded_degree_counts/bounded_degree_counts.tex#L311-L334) [§28 · L367–376](graph-algorithms/bounded_degree_counts/bounded_degree_counts.tex#L367-L376) [§28 · L405–427](graph-algorithms/bounded_degree_counts/bounded_degree_counts.tex#L405-L427) [§28 · L456–458](graph-algorithms/bounded_degree_counts/bounded_degree_counts.tex#L456-L458) [§28 · L523](graph-algorithms/bounded_degree_counts/bounded_degree_counts.tex#L523).

### N5

**Polynomial space for the pseudoforest polynomials**

Study 30 leaves the space bound open for its clique route. **The same time order with polynomial space follows under the scalar Boolean contraction input.** Keep its degree splitting, signed sums and interpolation. After removing isolates let M = Θ(m) be the edge count after splitting, with maximum degree three. For large M use K = ⌊(M/6)^(1/4)⌋ groups in its balancing lemma. We no longer need a particular sequence of supported clique orders.

Each pair, or a group internally, has O(√M) edges. Its intergroup string includes K² parity bits and a constant number of bits per edge slot, totaling O(√M). Regard individual bits as Boolean wires. There are O(M) wires, maximum degree O(M^(3/4)), and only K local tables. Evaluate any entry by enumerating internal states one at a time in 2^O(√M) polynomial-input time and polynomial space. At interpolation points all intermediate entries have polynomial bit length.

Subdivide each wire once by equality to get a bipartite network. Only O(M^(1/4)) nodes can have entries outside {0,1}. Study 34 Lemma 2.2 therefore applies, with room in both the degree and exceptional-node budgets. Alternatively apply 19 Theorem 4.1 at fixed ν < 1/8 with enough precision. Restore isolate factors and interpolate as in 30. This yields **2^O(m/√log m) poly(n) time and polynomial space** for both polynomials. The original clique input alone gives no such space guarantee.

Sources [§30 · L644–653](graph-algorithms/pseudoforests/pseudoforests.tex#L644-L653) [§30 · L710–757](graph-algorithms/pseudoforests/pseudoforests.tex#L710-L757) [§30 · L803–850](graph-algorithms/pseudoforests/pseudoforests.tex#L803-L850) [§30 · L926–927](graph-algorithms/pseudoforests/pseudoforests.tex#L926-L927) [§34 · L240–274](graph-algorithms/dense_counts/dense_counts.tex#L240-L274) [§19 · L552–570](sat/subexponential_sat/subexponential_sat.tex#L552-L570).

### N6

**Counting sparse deletion patterns by entropy**

**A further conditional improvement for both deletion papers.** Use study 23 Theorem 5.1 with one bounded-width CNF gate, additive input scores and a Hamming interval. Choose Δ = ⌈√log k⌉ for large k. Even the original active-size bounds leave Oᵣ(k log k) deletion positions in 28 and O(k√log k) positions in 31. Keep only the active assignments.

In 28, forbid keeping an overloaded vertex together with any r′ᵥ+1 of its undecided neighbors. Each forbidden tuple contributes a clause of width at most r+2. Locked centers need no deletion bit. In 31 keep a canonical side bit only for a modulator vertex with two eligible sides. Inline the local conditions and pair conflicts as constant-width clauses. At most 5k side bits supplement the deletion bits. Restrict the total Hamming weight to at most k in 28 and 6k in 31. Record deletion count separately as the score and extract only permitted budgets. In the latter paper count partitions at this step, then apply its correction identity.

The binomial sum for these words is at most 2^Oᵣ(k log log k). Take N = Θᵣ(k log log k) large enough to cover that binomial sum on the log scale, B = Oᵣ(log k) and H = Oᵣ(log log k) in study 23. The depth is one and the number of clauses is unrestricted. Including disjoint branching and the free factors gives **2^Oᵣ(k(log log k)²/√log k) poly(input) time and polynomial space** under the hypotheses of 23. The branch exponent is Oᵣ(k log log k/√log k).

**Signed unary weights.** Let I denote input length. If log₂ I > N, enumerate the allowed words in polynomial input time. Otherwise use the two rounds of Chinese remaindering from 29. First take enough primes p of polynomial size in I to reconstruct the signed answer from a polynomial bit bound. Replace local weights by residues in [0,p−1]. Since log p = O(N) and there are polynomially many active positions in N, this new integer sum has poly(N) bits. Reconstruct it using primes q of magnitude poly(N).

For each q, forbid zero-residue choices. Express nonzero weights as powers of a generator modulo q by a polynomial-size table. Use the sum of the local exponents as score, adding a radix larger than the maximum summed exponent for each deletion. Scores remain polynomial in N. Each score count now contributes the appropriate power times its count modulo q. Reconstruct each integer sum, then reduce modulo p and perform the outer reconstruction. Apply fixed and free factors separately. This extends the argument to signed vertex factors. The single-score argument here does not assume arbitrary edge factors are unary.

Sources [§23 · L593–656](sat/layer_count/layer_count.tex#L593-L656) [§28 · L311–345](graph-algorithms/bounded_degree_counts/bounded_degree_counts.tex#L311-L345) [§31 · L425–439](graph-algorithms/split_polar_counts/split_polar_counts.tex#L425-L439) [§31 · L462–474](graph-algorithms/split_polar_counts/split_polar_counts.tex#L462-L474) [§31 · L495–510](graph-algorithms/split_polar_counts/split_polar_counts.tex#L495-L510) [§29 · L912–927](graph-algorithms/feedback_sets/feedback_sets.tex#L912-L927).

### N7

**Coloring with few dense outside profiles**

Study 31 Theorem 1.4(b) charges the edge count of the twin quotient. For fixed q colors let k be the cover size and p the number of outside profiles. Use one-hot choices of colors on the cover and one choice of a nonempty subset A of allowed colors for each profile. Forbid internal conflicts and choices with a neighboring cover color in A. There are O_q(k+p) bits and bounded-width constraints, regardless of how dense the neighborhoods are.

For multiplicity m, weight the choice A by the number of onto maps from the m labeled vertices to A. By inclusion–exclusion this is the sum over subsets U of A of (−1)^(|A|−|U|) |U|ᵐ. Every extension uses one exact color set. If h colors remain available, the weights sum to hᵐ. This is a unary weight on the corresponding selection bit. The script checks the identity for several small sizes.

Use N6's signed-score reconstruction, this time with the unrestricted cube, N = O_q(k+p) and constant density parameter B. Study 23 gives polynomial space and time **2^O_q((k+p) log log(k+p)/√log(k+p)) poly(input)**. This helps when there are few dense profiles. Retain the original estimate on sparse quotients. Unrestricted p can be large, so the hardness implication in 31 is unaffected.

Sources [§31 · L168–179](graph-algorithms/split_polar_counts/split_polar_counts.tex#L168-L179) [§31 · L588–595](graph-algorithms/split_polar_counts/split_polar_counts.tex#L588-L595) [§23 · L593–655](sat/layer_count/layer_count.tex#L593-L655) [§29 · L912–927](graph-algorithms/feedback_sets/feedback_sets.tex#L912-L927).

## Study index

The study titles below follow the overview. Each links to the main LaTeX source. A link to a comparison records the scope of this scan, without certifying the rest of a manuscript.

| Study | Reading guide | Entries |
| --- | --- | --- |
| 01 | [From polynomial products to barrel shifters](circuits/sqrtlog_package/paper.tex) | [M6](#m6) · [S5](#s5) |
| 02 | [Shallow arithmetic and undirected network coding](circuits/boolean_arithmetic_network_coding/boolean_arithmetic_network_coding.tex) | [M6](#m6) · [E5](#e5) · [S5](#s5) · [S10](#s10) |
| 03 | [Permanent hardness with consecutive exponents](circuits/vandermonde/vandermonde.tex) | [M6](#m6) |
| 04 | [Arithmetic hardness at a single spin](circuits/boundary_spins/boundary_spins.tex) | [M6](#m6) |
| 05 | [Summing Cartesian products of intervals](circuits/box_circuits/box_circuits.tex) | [M6](#m6) · [S5](#s5) |
| 06 | [Fourier circuits of logarithmic depth](fourier-algorithms/fourier_depth/fourier_depth.tex) | [M6](#m6) · [E5](#e5) · [S5](#s5) |
| 07 | [Why convolution can cost more than a transform](fourier-algorithms/nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex) | [M4](#m4) · [E4](#e4) · [E7](#e7) · [E8](#e8) · [D3](#d3) · [S3](#s3) · [S6](#s6) · [N1](#n1) · [N2](#n2) |
| 08 | [How the choice of Fourier bases changes the cost](fourier-algorithms/complexity_results/finite_group_fft.tex) | [M4](#m4) · [E4](#e4) · [D3](#d3) · [S3](#s3) · [N1](#n1) · [N2](#n2) |
| 09 | [Fourier circuits beyond solvable groups](fourier-algorithms/fourier_extensions/bruhat_fft.tex) | [M4](#m4) · [E9](#e9) · [S3](#s3) |
| 10 | [Which group sums should be cached?](fourier-algorithms/summary_complexity/summary_complexity.tex) | [M6](#m6) · [S6](#s6) |
| 11 | [A Fourier lower bound uniform in the batch size](fourier-algorithms/fourier_extensions/unrestricted_batches.tex) | [M4](#m4) · [E4](#e4) · [S3](#s3) |
| 12 | [How far matrix batch costs depart from additivity](fourier-algorithms/complexity_results/matrix_batches.tex) | [M6](#m6) · [E2](#e2) · [D3](#d3) · [S9](#s9) |
| 13 | [Minimum cuts localize contraction costs](tensors/cuts_and_circuits/cuts_and_circuits.tex) | [M6](#m6) · [D3](#d3) · [S9](#s9) |
| 14 | [How much rank can a flattening miss?](tensors/odd_tensor_rank/odd_tensor_rank.tex) | [M6](#m6) · [S9](#s9) |
| 15 | [Bilinear transforms read by a finite automaton](tensors/local_bilinear/local_bilinear.tex) | [M6](#m6) · [S5](#s5) · [S9](#s9) |
| 16 | [When local rank loss cancels the Fourier overhead](tensors/singular_tensor_transforms/singular_tensor_transforms.tex) | [M6](#m6) · [S6](#s6) |
| 17 | [Rank as a third matrix dimension](tensors/matrix_decompositions_pseudoinverse/matrix_decompositions_pseudoinverse.tex) | [M6](#m6) · [E16](#e16) · [S9](#s9) |
| 18 | [How often must a matrix leave fast memory?](tensors/euclidean_io_complexity/euclidean_io_complexity.tex) | [M6](#m6) · [E2](#e2) · [E6](#e6) · [S9](#s9) |
| 19 | [Counting by density or by incidence blocks](sat/subexponential_sat/subexponential_sat.tex) | [M5](#m5) · [E14](#e14) · [S1](#s1) · [S2](#s2) · [S10](#s10) · [N3](#n3) · [N5](#n5) |
| 20 | [The cost of cycles in a normalized formula](sat/subexponential_sat_cycles/subexponential_sat_cycles.tex) | [M5](#m5) · [S1](#s1) · [S2](#s2) |
| 21 | [Local cycles and arbitrary integer precision](sat/sat_cyclic_core/paper.tex) | [M5](#m5) · [E14](#e14) · [S1](#s1) · [S2](#s2) · [N3](#n3) |
| 22 | [Counting finite-state constraints by occurrences](sat/subexponential_sat_progress/subexponential_sat_progress.tex) | [M5](#m5) · [S1](#s1) · [S2](#s2) |
| 23 | [Shallow circuits with unrestricted wiring](sat/layer_count/layer_count.tex) | [M6](#m6) · [S2](#s2) · [S10](#s10) · [N6](#n6) · [N7](#n7) |
| 24 | [Low violation counts and small hitting sets](sat/sparse_outputs/sparse_outputs.tex) | [M6](#m6) · [S10](#s10) |
| 25 | [The number of witnesses per visible solution](projected-counting/fiber_spectra/fiber_spectra.tex) | [M2](#m2) · [D2](#d2) · [S4](#s4) |
| 26 | [Support of circuit outputs and quantum measurements](projected-counting/spectral_counting/spectral_counting.tex) | [M2](#m2) · [D2](#d2) · [S4](#s4) |
| 27 | [Exact uniform draws from an unknown set](projected-counting/perfect_projection/perfect_projection.tex) | [M2](#m2) · [S4](#s4) |
| 28 | [Deletion to prescribed degrees and vertex covers](graph-algorithms/bounded_degree_counts/bounded_degree_counts.tex) | [M6](#m6) · [E14](#e14) · [E15](#e15) · [S7](#s7) · [N4](#n4) · [N6](#n6) |
| 29 | [Counting every deletion that breaks all cycles](graph-algorithms/feedback_sets/feedback_sets.tex) | [M6](#m6) · [E14](#e14) · [S2](#s2) · [S7](#s7) · [N6](#n6) · [N7](#n7) |
| 30 | [Pseudoforests and the bicircular Tutte polynomial](graph-algorithms/pseudoforests/pseudoforests.tex) | [M6](#m6) · [S7](#s7) · [N5](#n5) |
| 31 | [Split partitions, deletion counts and coloring](graph-algorithms/split_polar_counts/split_polar_counts.tex) | [M6](#m6) · [E14](#e14) · [E15](#e15) · [E16](#e16) · [S7](#s7) · [S10](#s10) · [N6](#n6) · [N7](#n7) |
| 32 | [Paths, cycles and excess over shortest distance](graph-algorithms/long_paths/long_paths.tex) | [M6](#m6) · [S7](#s7) |
| 33 | [Distinct tour costs on arbitrary digraphs](graph-algorithms/tour_spectra/tour_spectra.tex) | [M6](#m6) · [S7](#s7) |
| 34 | [Permanents and tours in dense structured matrices](graph-algorithms/dense_counts/dense_counts.tex) | [M6](#m6) · [E14](#e14) · [S2](#s2) · [S7](#s7) · [N5](#n5) |
| 35 | [The cost of a binary alphabet](models-and-reductions/automata_logspace_nc_pit/automata_logspace_nc_pit.tex) | [E3](#e3) · [E16](#e16) |
| 36 | [Total search and the cost of oracle access](models-and-reductions/tfnp_equilibria_oracle_lp/tfnp_equilibria_oracle_lp_corrected.tex) | [E1](#e1) · [S10](#s10) |
| 37 | [Two qubits retain the first challenge](models-and-reductions/unitarity-and-sumcheck/unitarity-and-sumcheck.tex) | [M1](#m1) · [D1](#d1) |
| 38 | [Can a later message recover its parent?](models-and-reductions/unitarity_and_sumcheck/unitarity_and_sumcheck.tex) | [M1](#m1) · [D1](#d1) |
| 39 | [Binary fields and the unknown logarithm scale](discrete-logarithms/binary-logarithms/paper/binary-logarithms.tex) | [M6](#m6) · [E11](#e11) · [D4](#d4) · [S8](#s8) |
| 39b | [Binary logarithms · vector-bundle supplement](discrete-logarithms/binary-logarithms/paper/bundles/binary-logarithms.tex) | [M6](#m6) · [D4](#d4) · [S8](#s8) |
| 40 | [Isolating a logarithm on an elliptic curve](discrete-logarithms/hexagon-source/main.tex) | [M6](#m6) · [E16](#e16) · [D4](#d4) · [S8](#s8) |
| 41 | [Lattice point counts with large rational offsets](computational-number-theory/exact_lattice_count/exact_lattice_count.tex) | [M6](#m6) · [D4](#d4) |
| 42 | [From group convolution to relation lattices](computational-number-theory/post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex) | [M4](#m4) · [E7](#e7) · [E8](#e8) · [E9](#e9) · [E10](#e10) · [E11](#e11) · [E12](#e12) · [E13](#e13) · [E16](#e16) · [D3](#d3) · [S3](#s3) · [S8](#s8) · [N1](#n1) |
| 43 | [How long can an ordinal answer be?](ordinal-arithmetic/cnf_complexity/cnf_complexity.tex) | [M3](#m3) · [S9](#s9) |
| 44 | [A power length that encodes a product](ordinal-arithmetic/ordinal_acceleration/ordinal_acceleration.tex) | [M3](#m3) · [S9](#s9) |
| 45 | [Batches of lengths and ordered matrix products](ordinal-arithmetic/ordinal_arithmetic/ordinal_arithmetic.tex) | [M3](#m3) · [S9](#s9) · [S10](#s10) |

## Reproduction

From this directory run `python -I -B audit_checks.py` with Python 3.10 or newer and assertions enabled. The script also reproduces the label-sensitive and label-independent text comparisons. When running a copy elsewhere, pass the path to the complexity-theory directory as its argument. The script checks the packing and reciprocal counterexamples, elementary group calculations, moment histograms, the four-cycle partitions, degree-cap inequalities, the coloring identity and a rational interval for the wreath-product exponent. The finite checks illustrate the arguments. The proofs and limitations are in the corresponding entries.
