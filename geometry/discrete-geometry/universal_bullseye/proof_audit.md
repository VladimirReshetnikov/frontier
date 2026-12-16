# Proof audit: The Universal Bullseye

Audit date: **23 November 2026**.

## 1. Exact logical setting

The theorem is proved in ZFC. The only substantial choice principle used is the well-ordering theorem, to enumerate continuum many requirements and perform a recursion of length `𝔠`.

No continuum hypothesis is used. No regularity assumption on `𝔠` is used.

## 2. Cardinal bookkeeping

### Number of requirements

For a fixed finite dimension, the ambient space has cardinality `𝔠`. The number of countable sequences, hence of at-most-countable subsets, is

`𝔠^{ℵ₀} = (2^{ℵ₀})^{ℵ₀} = 2^{ℵ₀·ℵ₀} = 𝔠`.

Each countable set has at most `2^{ℵ₀}=𝔠` binary labelings. There are countably many finite dimensions and a countable base in each. Repeating every pattern/open-set demand with an index `ξ<𝔠` still gives exactly `𝔠` requirements. There are at most `𝔠` perfect subsets of `[0,∞)` because every closed set is determined by an open complement and a countable base.

### Size before a stage

Before an ordinal stage `α<𝔠`, at most countably many radii have been added at each earlier stage. Therefore the number already added is at most

`|α|·ℵ₀ = max(|α|,ℵ₀) < 𝔠`.

This remains valid even if `𝔠` is singular. The same estimate applies to used translations.

**Audit result:** sound.

## 3. Fresh-radii translation lemma

Given a countable set `A⊂R^d`, an old-radius set `D` of size `<𝔠`, a forbidden translation set `F` of size `<𝔠`, and a nonempty open set `U`:

1. Choose a direction `v` not orthogonal to any difference `a-b`, `a≠b`. The forbidden directions form a countable union of proper closed hyperplanes; Baire category prevents this union from covering `R^d`.
2. Choose a nondegenerate segment `L={x+sv}` inside `U`.
3. For fixed `a∈A` and `r∈D`, the equation `||a+x+sv||=r` is quadratic in `s`, with at most two solutions.
4. For distinct `a,b∈A`, equality `||a+x+sv||=||b+x+sv||` is linear in `s`. The coefficient is nonzero by the choice of `v`, so there is at most one solution.
5. The union of all old-radius, collision, and forbidden-translation points has cardinality `<𝔠`; a finite union of cardinals below `𝔠` is below `𝔠`.
6. The segment has cardinality `𝔠`, so an admissible point remains.

The proof does not silently use regularity of `𝔠`: each old-radius fiber is finite, so the total old-radius obstruction has size at most `ℵ₀·|D|<𝔠`.

**Audit result:** sound.

## 4. Consistency of the transfinite coloring

At a pattern stage, all new radii are distinct from one another and avoid the entire previously colored domain. Assigning their requested colors therefore creates no conflict. Later stages never recolor a radius.

At a perfect-set stage, the perfect set has cardinality `𝔠`, while fewer than `𝔠` radii have been colored. Two fresh radii can therefore be selected and assigned opposite colors.

At limit stages, unions are functions because the partial colorings form an increasing chain.

After all stages, uncolored radii may be assigned color zero arbitrarily; this cannot invalidate any fulfilled requirement.

**Audit result:** sound.

## 5. Universal translation property

For a given pattern and open set, choose a basic open subset. The requirement is processed once for every `ξ<𝔠`, producing `𝔠` witnesses. Used translations are globally avoided, so these witnesses are distinct.

More strongly, every pattern-stage witness uses only radii that were fresh at its stage. A later witness avoids the entire permanent colored domain, so the selected witness spectra are pairwise disjoint. This proves the ring-disjoint strengthening.

There are at most `𝔠` translations in `R^d`, so the witness set has exactly cardinality `𝔠`.

**Audit result:** sound.

## 6. Successes and failures

For a nonempty pattern, flip the prescribed color of one point. Every witness to the flipped pattern is a failure of the original pattern. The universal property supplies `𝔠` such failures in every nonempty open set.

**Audit result:** sound; nonemptiness is essential and is explicitly assumed.

## 7. Perfect-set and measure consequences

Both radius colors meet every nonempty perfect subset of `[0,∞)` because each perfect set receives one fresh radius of each color.

A measurable positive-measure subset of the real line contains a nonempty perfect subset. Therefore no measurable positive-measure set can lie inside either radius color: the opposite color would have to meet the contained perfect set.

In a bounded interval `I`, inner measure is zero. If a measurable cover of one color had measure less than `m(I)`, its complement in `I` would be a positive-measure measurable subset of the opposite color, contradiction. Thus outer measure is `m(I)`.

**Audit result:** sound.

## 8. Spherical-shell consequence

For a measurable positive-volume subset `M` of one spatial color in a shell, polar integration gives a measurable positive-measure set of radii with nonempty positive spherical slice. Those radii lie in the corresponding radius color, contradicting the one-dimensional measure conclusion.

The outer-volume assertion follows by taking the measurable complement of any purported sub-full-volume cover; that complement would be a positive-volume measurable subset of the opposite color.

The `d=1` case uses the two-point version of polar coordinates and remains valid.

**Audit result:** sound.

## 9. Sharpness

For a fixed ambient coloring and a set `A` of cardinality `𝔠`, only `𝔠` translations exist, so at most `𝔠` labelings of `A` can be induced. But `A` has `2^𝔠>𝔠` binary labelings. Thus arbitrary continuum-sized patterns cannot all be realized by translations of any fixed coloring, radial or otherwise.

**Audit result:** sound.

## 10. Executable finite illustration

`finite_demo.py` implements eight finite pattern stages inside the same prescribed open disk of translation vectors. It explicitly computes the linear and quadratic forbidden parameters, chooses legal parameters, and verifies:

- every translation remains inside the open disk;
- radii are distinct within each witness;
- no witness radius was used by an earlier witness;
- all forty assigned radii are mutually distinct across the eight selected copies.

This script is an illustration and regression check for the finite geometric step. It is not a computational proof of the transfinite theorem.

## 11. Remaining epistemic limitations

- The novelty assessment is literature-search based, not an absolute priority certificate.
- The construction is nondefinable as presented and not algorithmic.
- The manuscript does not determine whether the universal translation property alone can be achieved by a Lebesgue-measurable radius coloring.
- The proof has not been formally verified in a proof assistant or peer reviewed.
