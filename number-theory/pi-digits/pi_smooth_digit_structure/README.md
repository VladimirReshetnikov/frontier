# Smooth multipliers, additive digit structure, and Gaussian fluctuations of pi

This research package contains a detailed LaTeX paper and compiled PDF,
complete proofs of its deductions, a source audit, and reproducible exact
finite calculations.

**The paper does not prove normality or simple normality of pi.** It establishes
additional restrictions on its digit structure, a Gaussian limit for
Fourier sums, and a Brownian functional limit for centered digit-count paths,
all distributional statements averaged over growing multiplier intervals. The arithmetic input
is the explicitly identified curve-period Subspace Theorem in the linked
OpenAI formalization. That upstream theorem was inspected at its exported
source and interface; the upstream Lean development was not independently
rebuilt in this work.

## Results and relation to all eight supplied papers

1. **Gaussian multiplier fluctuations.** For each fixed base, normalized
   Fourier sums of the actual radix orbit have circular Gaussian limiting
   moments and distribution when the integer multiplier is averaged over a
   suitable interval of length H_N with log(H_N)=o(N). The same interval
   sequence works for every fixed moment, uniformly over interval starts.
   An elementary count of exact radix-power resonances makes this fluctuation
   law explicit. The added weighted-block paper already gives strong joint
   motif ensemble laws; the present Gaussian statement is an additional
   consequence and is not presented as a replacement for those joint laws.
   The paper also proves a **Brownian functional limit for the entire digit-count
   path**, with explicit covariance and a uniform tightness proof. This extends
   the scalar digit-count central limit already in `pi_common_denominators`.
2. **Sharp additive structure for overlapping long blocks.** Suitable families
   of linearly many, possibly highly overlapping digit blocks satisfy eventual
   `B_h` properties modulo their radix power. The statement includes repeated
   indices, the endpoint condition on spacing, and exact additive energies.
   Consecutive binary blocks give the Sidon case. This differs from the added
   paper's exponential coefficient-box packing on a fixed number of disjoint
   macroscopic blocks.
3. **Intrinsic denominator bounds through cancellation.** A descent argument
   replaces the size of a sparse smooth representation by the absolute value
   of the resulting denominator. This removes any restriction on the size of
   a chosen representation. The underlying representation-height separation
   for a fixed finite prime set is reproved as a supporting lemma; it is
   already a special case of the added weighted-block paper's stronger theorem.
4. **Distance from every fixed linear-complexity class.** Early-block
   distinctness gives superlogarithmic insertion/deletion/substitution distance
   from comparison words with any fixed linear factor-complexity bound, on
   the stated moving intervals. Finite disjoint-cell certificates are supplied.
5. **A uniform mixed-radix consequence.** For arbitrary schedules in a fixed
   finite radix alphabet, the longest repeated block of radix-and-digit labels
   in a prefix of length N is o(N), uniformly over schedules. This is developed
   as a digital consequence of the available smooth-multiplier separation.
   Both labels are required: equal digit strings in different radices need
   not define identical cylinders.

The Gaussian theorem concerns a distribution over growing sets of multipliers.
It does not estimate a fixed multiplier, such as h=1. The paper states the
additional polynomial-window moment control that would imply normality, and
does not claim that control. Biased examples clarify the limits of the scalar
separation and fluctuation statements. The BBP discussion likewise identifies
the unresolved cancellation estimate.

The eight-paper baseline includes `pi_weighted_blocks`, supplied during this
research. Its weighted integer-coordinate theorem already permits arbitrary
smooth parts and variable coefficients, and therefore contains our fixed
coefficient smooth-height estimate. It also establishes exponential packing
for a fixed number of disjoint blocks and joint motif ensembles. These results,
along with the earlier superlinear fixed-base complexity and o(N) early
repeats, are credited as prior work. No general priority claim is made for
the deductions without a broader literature investigation.
The subsequently supplied `pi_common_denominators` is also credited for its
common-denominator and overlap formulas, box counts, scalar digit-count central
limits, and Poisson run law. None of those is claimed as a new theorem here.
Its full-field sparse-generator construction is not needed for our deductions;
our scalar barriers have separate proofs in the manuscript.

## Files

- `pi_smooth_digit_structure.tex`: complete manuscript source.
- `pi_smooth_digit_structure.pdf`: compiled manuscript.
- `SOURCE_AUDIT.md`: inspected upstream statements, dependencies, prior-paper
  baseline, and verification limits.
- `source_manifest.json`: pinned GitHub paths and blob hashes, plus SHA256
  hashes of all eight supplied ZIP archives and their main LaTeX sources.
- `CHECKS.md`: finite findings, certification method, and interpretation.
- `code/verify.py`: certified block energies, smooth-multiplier signatures,
  and labeled mixed-radix repeats.
- `code/certify_prefix.py`: independent exact certification of 65,536 binary
  fractional digits using Machin's identity and integer interval bounds.
- `code/edit_certificate.py`: exact disjoint-cell edit certificates, with
  exhaustive small checks of the finite combinatorial machinery.
- `code/resonances.py`: exact small ordered-sum resonance counts.
- `data/`: certified binary digits and their rational enclosure certificate.
- `checks/`: exact machine-readable outputs, including the edit certificates
  rerun on the independently certified data.

## Reproduce the calculations

Python 3.10 or later is sufficient. All calculation scripts use only the
standard library. They require neither network access nor the original
attachments.

```sh
bash verify.sh
```

The script regenerates the principal JSON outputs and the binary prefix
certificate inside this package. The 65,536-bit certificate takes about ten
seconds in the environment used to prepare the paper; total runtime depends
on the machine. No random number generator is used.

Individual commands are:

```sh
python3 code/verify.py --output checks/finite_results.json
python3 code/certify_prefix.py --output-dir data
python3 code/edit_certificate.py data/pi_binary_65536.txt --output checks/edit_certificates.json
python3 code/resonances.py --output checks/resonances.json
```

Every pi-dependent digit floor is certified by agreement of two rational
enclosure endpoints. The small case n=16 in the consecutive binary Sidon
experiment contains a genuine collision; its exact witness and energy excess
are retained. The absence of collisions at larger tested sizes is a finite
observation and supplies no effective asymptotic threshold.

## Rebuild the paper

Install Tectonic, or a standard LaTeX distribution with `pdflatex` and the
packages used in the manuscript, then run:

```sh
bash build.sh
```

The script prefers Tectonic when available; otherwise it runs `pdflatex`
twice. Tectonic reruns TeX as required and may fetch missing resource files on
its first execution. Both compiler paths write into the package's `build/`
directory. The script requires a newly generated nonempty PDF and validates
it with `pdfinfo` when that utility is available, then copies it to the
package root. No external bibliography program is needed. The scripts do
not build or modify the upstream Lean repository.
