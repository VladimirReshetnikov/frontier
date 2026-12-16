# Beyond a Single Base

## Smooth Multipliers and Additive Structure in the Digits of Pi

Research report prepared for Vladimir Reshetnikov, 13 December 2026.

The paper develops further structural consequences for the digits of pi after reviewing all eight supplied manuscripts and selected source files from the cited repositories. It does not prove simple normality or full normality. Its arithmetic conclusions are deductions from the explicitly stated curve-period Subspace Theorem (CPST); the finite identities, computations, and elementary counterexample have separate proofs.

## Main conclusions

**Heavily overlapping blocks can retain optimal logarithmic packing.** Fix a radix b>=2 and a number r>=2 of blocks, let their length be m, and put

    Q = floor(b^(gamma*m)),  0 < gamma < 1/(r+1),
    g = ceil(log_b Q),
    W_j = floor(b^m * frac(b^(j*g) * pi)),  0 <= j < r.

The Q^r coefficient-box residues b^(-m) sum_j u_j W_j modulo 1, with 0<=u_j<Q, are distinct for sufficiently large m and have minimum circular spacing Delta satisfying

    log_b Delta = -r*log_b Q + o(m).

All their source digits fit within m+(r-1)g positions. As gamma approaches 1/(r+1), this span approaches 2r*m/(r+1), which is less than 2m. A gap t with b^t<Q creates an explicit pair at distance at most b^(t-m), or an exact collision, so the stated logarithmic start-gap condition is sharp for this full coefficient box. The eighth supplied manuscript already proves the underlying overlap-sensitive arithmetic spacing lemma: the contribution here is its explicit finite-block corollary, the relation classification, and the sharp short-gap obstruction.

**Small block relations are exact radix relations.** The finite rounding inequality transfers a relation among blocks to a small value of pi times an integer polynomial C(b). Under the stated coefficient and length conditions, a sufficiently small relation forces C(b)=0. Thus C(T) is divisible by T-b, and the resulting block relation is explicitly expressed using the beginning and ending digits. The report also obtains higher-order additive uniqueness and minimum collision energy for suitable growing pools of blocks, with the carry boundary stated explicitly.

**Every bounded varying-radix schedule has sublinear repeated labelled blocks.** For 2<=b_n<=B, the greedy expansion of frac(pi) is encoded by the pairs (b_n,d_n). Uniformly over all such schedules, its longest repeated labelled substring within the first N positions is o(N), and its labelled factor complexity p(n) satisfies p(n)/n -> infinity. The radix labels are essential. If the schedule is k-automatic, the digit sequence is not k-automatic in that same indexing base. Joint versions compare powers of pi under different bounded schedules when the compared radix labels agree.

**Intrinsic smooth length diverges for good approximations.** For a fixed finite prime set S, let U_S consist of the positive integers with prime factors in S and let ell_S(q) be the minimum number of signed terms from U_S needed to represent q. CPST and the classical nondegenerate S-unit equation theorem imply, for every fixed K and epsilon>0, that

    ell_S(q) <= K  =>  ||q*pi|| > |q|^(-epsilon)

for all sufficiently large |q|. In particular, if p_n/q_n are convergents of pi, then

    ell_S(A*p_n + B*q_n) -> infinity

for every fixed integer pair (A,B)!=(0,0). Both numerators and denominators are covered. With S={2,3}, this is a signed double-base statement about terms 2^a*3^b. A vector version gives analogous restrictions on the nonconstant coefficients of sufficiently good fixed-degree polynomial approximants to pi. No effective rate is claimed.

## Relationship to the eight supplied papers

The fixed-complexity smooth separation and weighted elimination used here are inherited from the supplied weighted-block paper. The three earlier sparse/block-complexity papers already contain the single-base complexity, repetition, and nonautomaticity conclusions. These are credited rather than presented as new.

The final supplied paper, `pi_common_denominators(1).zip`, adds common-denominator and multiplier results, overlap-sensitive spacing, and a stronger obstruction to proving normality from qualitative arithmetic alone. Its field construction gives zero-density transcendental generators x for which the entire field Qbar(x) satisfies the integer Subspace Theorem. Its refinement excludes every universal prescribed divergent factor above linear complexity. The report credits this as a supplied result and explains its proof and scope.

That full-field construction supersedes the independently proved elementary barrier retained here. The latter treats the entire fixed-complexity scalar smooth-sum separation family and supplies a direct probabilistic proof, but does not improve the eighth paper's field theorem. Neither construction identifies its sparse generator with pi or gives it pi's particular BBP or period representation.

Publication priority for the further formulations in this report has not been established.

## Files

- `pi_smooth_radices.tex`: complete main source, including bibliography and inline numerical tables.
- `pi_smooth_radices.pdf`: compiled paper.
- `code/verify.py`: exact finite verification using the Python 3 standard library.
- `figures/overlap_geometry.pdf` and `.png`: vector figure and preview comparing the required source spans.
- `code/plot_geometry.py`: Matplotlib source for the geometric figure.
- `checks/results.json`: full numerical output and the rational enclosure certificate for pi.
- `checks/pi_binary_2048.txt` and `checks/pi_hex_1024.txt`: certified finite digit strings.
- `checks/*_table.tex`: recalculated table-row fragments for comparison with the main source.
- `SOURCE_AUDIT.md`: dependency, provenance, review, and verification scope.
- `source_manifest.json`: exact source-archive and main-TEX hashes, upstream Git paths and blobs, and repository snapshots.
- `build.sh`: verifier followed by PDF compilation.
- `SHA256SUMS`: hashes of every included file except the checksum file itself.

The supplied source archives and the upstream Lean repository are not needed to compile the report and are not reproduced in this deliverable. The provenance manifest identifies exactly which versions were reviewed.

## Reproduction

From the unpacked directory run:

```sh
bash build.sh
```

The script first runs `python3 code/verify.py`. It uses the included vector figure, regenerating it with Matplotlib only if that PDF is missing. It then prefers

```sh
tectonic -k --keep-logs pi_smooth_radices.tex
```

and otherwise uses `latexmk -pdf -interaction=nonstopmode -halt-on-error`. A working TeX installation with the document's standard packages is required; Tectonic may need its bundle cached or available. The Python verification itself has no network or third-party-package requirement. Regenerating the optional figure from its source additionally requires Matplotlib; run `python3 code/plot_geometry.py` to do so.

The main TEX contains inline copies of the generated numerical rows. Running the verifier recalculates `checks/results.json`, the digit files, and the table fragments; it does not edit the main TEX automatically. If computation parameters are changed, compare and update the inline tables before rebuilding the PDF. Rebuilding with unchanged parameters should reproduce the mathematical content; byte-identical PDFs across TeX versions are not promised.

## What the computation verifies

The script constructs an integer rational enclosure using Machin's identity and alternating arctangent series. Both endpoints give the same requested floors, certifying 8192 binary places and every extracted finite block used in the tests. It writes 2048 binary digits and 1024 hexadecimal digits.

It checks 15 finite pair-sum/energy configurations; nine constant, alternating, and Thue-Morse radix examples; four smooth-orbit sets up to 2^32 at 20 hexadecimal places; three binary higher-order sum configurations; and three overlapping coefficient boxes with 32768 coefficient tuples each. It also checks 1703 power-sum uniqueness instances, the sharp carry counteridentity, 101 rational BBP identities, and 20 exact finite BBP recurrence/tail-splitting identities. Reported circular gaps are gaps between exact integer block codes.

These computations verify finite formulas, certified digits, and enumerated counts. They do not verify CPST, the field-construction proof, ineffective asymptotic thresholds, publication novelty, or normality. The new mathematical deductions are not accompanied by a new Lean formalization. The full upstream Lean development was not rebuilt or kernel-replayed in this investigation.
