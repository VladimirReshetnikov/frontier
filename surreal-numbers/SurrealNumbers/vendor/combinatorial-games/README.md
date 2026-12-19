# Vendored combinatorial-games dependency

This directory contains the transitive source dependencies of
`CombinatorialGames.Surreal.Division`, `CombinatorialGames.Surreal.Ordinal`,
`CombinatorialGames.Surreal.Real`,
`CombinatorialGames.Surreal.Leading`,
`CombinatorialGames.Surreal.HahnSeries.Basic`,
and `CombinatorialGames.Game.Graph`
from [vihdzp/combinatorial-games](https://github.com/vihdzp/combinatorial-games),
commit `3c6dcdbc1ce9e4a16f9b6aa16ee485a744568404`.
`UPSTREAM_MODULES.txt` lists the exact 28 imported upstream modules.

The source files retain their author and copyright notices and are licensed
under [Apache 2.0](LICENSE). The upstream commit pins Lean 4.31.0-rc2.
This subset uses the parent project's pinned Lean and Mathlib 4.36.0.
The [compatibility patch](compatibility.patch) records the local changes.

- Give the smallness witnesses explicitly in `Mathlib/Small.lean`.
- In `Game/Birthday.lean`, supply the intermediate set equality and
  the infimum's domain, use the nonempty open interval characterization
  of a prelimit, and remove a stale `SetLike.mem_coe` rewrite.
- Construct the two-element `Fintype Player` directly and finish the functor
  map equality by reflexivity.
- Use the current names for predicate membership, rational casts and
  dependent and ordinary conditionals, including in `Surreal.Pow` and
  `Surreal.HahnSeries.Basic`.
- Use the current `WellFounded` class for subpositions and game graphs.
- Reuse Mathlib's `Set.forall_mem_union` and `Set.exists_mem_empty`.
  In the loopy-game construction, open the `Pointwise` scope for negating
  sets of moves and give explicit witnesses for both bisimulation projections.
- Keep the induction hypotheses for short games general in `Game.Classes`
  and derive finiteness of subpositions by inclusion in a finite union.
- Annotate sets of games in the congruence argument of `Game.Basic`.
- Supply the power-of-two denominator when choosing a dyadic between two
  reals, and use the order isomorphism directly to compare indices in the
  shrunken support in `Surreal.HahnSeries.Basic`.
- Give the intermediate infimum explicitly in `NatOrdinal.Basic` and
  use the revised Lean doc-comment syntax tree in `Tactic.OrdinalAlias`.

The patch omits context lines. Apply it to the pinned upstream checkout with
`git apply --unidiff-zero compatibility.patch`.

No mathematical statement is changed. The root import and `lakefile.toml`
are local package scaffolding for this subset. Keeping the patched sources
here makes the dependency reproducible without moving the Mathlib pin or
requiring a separate remote fork. The parent project's build treats warnings
as errors and audits all imported project declarations transitively.

The library proves the ordered field of numeric games modulo equivalence.
It also supplies the natural-ordinal and ordinary-real embeddings, the
order-preserving monomial map `x ↦ ω^x`, and multiplicative leading-term and
leading-coefficient operations. Every nonzero surreal is Archimedean-equivalent
to a monomial. Subtracting its leading term strictly lowers its magnitude.
The small-support Hahn module supplies an ordered field with ordinal support
indexing and truncations. The SHA-256 of that module before the patch is
`0d60ca51024560c60b93527c42787501a7e972a44a8420065d73cd33864271e2`.
The root audit includes
all declarations in its `SurrealHahnSeries` namespace.
The parent project constructs its own explicit sign/game equivalence using the library's
game-graph recursion. Real closedness and the normal-form equivalence with Hahn
series remain separate formalization obligations.
