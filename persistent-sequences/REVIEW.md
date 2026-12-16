# Three budgets for persistent sequences

[Persistent sequences](README.md) · [Library](../README.md)

**Choose the operation whose cost cannot grow.** The same version history can make a design attractive for cuts and expensive for pushes. The costs below are worst-case in the respective word models.

| Workload | Representation and guarantee | Limitation |
| --- | --- | --- |
| [SliceJoin](slicejoin/slicejoin.pdf), Sections 4–10 | Hereditary density makes a small slice admissible without rebuilding it. Three levels give constant-time cuts and indexed reads, with joins of order $n/(\log n\log\log n)$. | A short view can retain a long allocation. |
| [Ladder](slicejoin/slicejoin.tex), variable height | For fixed $d\ge2$, edits use $O_d(1+n^{1/d}\log n)$ work and fresh words. Access has order $\log\log n$. | The new quantitative band theorem proves a matching order for mean access on balanced join histories with opaque atoms. |
| [TideSeq](tideseq/tideseq.pdf) | With bounded pages, pushes and pops take constant time, reads and splits take logarithmic time, and reachable space is linear. Growing pages trade endpoint work for faster reads. | The push bound applies to an allocation paid in one operation. A private mutable array filled gradually would invalidate the fanout argument. |
| [RankSort](ranksort/ranksort.pdf) | Sorts, reversals, copies and range statistics take square-root time up to logarithmic factors. Frozen rebuilds share a log while branches replay independently. | The matching common exponent is conditional on online Boolean matrix–vector multiplication (OMv), with the prescribed operations and preprocessing. |

## Why the access bounds agree

A balanced join creates a graph at every dyadic height. Under a polynomial saving in writes, define disjoint height bands with endpoints growing geometrically. For an atom to escape one band, some reference created above the band must reach below it. Counting the atoms reachable from those references gives a summable bound on missed bands. A path missing at least $k$ bands misses some band with index at least $k-1$. The resulting geometric tail bound works even for a path chosen specifically for that atom. It establishes optimal order for Ladder in this model. The earlier divergent-series criterion alone rules out constant time.

In a push-only history the argument changes. After $n$ pushes, every array has outdegree at most a constant times the single-push allocation budget. Count all atoms within a given depth to obtain TideSeq’s read bound. No large join occurs, so the balanced-join upper budget places no restriction on this history.

## A boundary test for lazy range edits

Two overlapping copies of a multiset may reach a shared gate. A clamp sends a threshold either to a constant outcome or to the unchanged threshold. A translation by $d$ sends it to $z-d$. Different translations require different arguments at that shared gate. Memoization by gate alone therefore cannot extend the RankSort bound to arbitrary translations. This obstruction concerns that particular algorithm.
