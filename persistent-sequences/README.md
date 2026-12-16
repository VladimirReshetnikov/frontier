# Persistent sequences

[Library](../README.md) · [Archive registry](../REGISTRY.md) · [Results and proof checks](REVIEW.md)

Start with SliceJoin for cuts and concatenation across versions, then TideSeq for end updates and reads. RankSort focuses on sorting a selected range and querying ranks.

**Reading order.** TideSeq describes itself as a follow-up to SliceJoin and includes its code for comparison. RankSort studies sorting a slice.

The tables below follow the subject matter. ZIP modification times are in Pacific time. See the [registry](../REGISTRY.md) for exact chronological order.

## Reports

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [SliceJoin and constant-time sequence cuts](slicejoin/README.md) | Studies the cost of joining transformed slices of persistent sequences, with attention to local block density and ordered range products. | [PDF](slicejoin/slicejoin.pdf) · [TeX](slicejoin/slicejoin.tex) | 2026-12-12 18:05:17 |
| [TideSeq and persistent sequence updates](tideseq/README.md) | Explores worst-case tradeoffs between pushes and pops at either end, indexed reads, range products, splits, and joins. | [PDF](tideseq/tideseq.pdf) · [TeX](tideseq/tideseq.tex) | 2026-12-12 18:36:41 |
| [Persistent sorting and range statistics](ranksort/README.md) | Describes a rope supporting independently editable versions, interval sorting, overlapping copies, reversals, quantiles and rectangular range sums. | [PDF](ranksort/ranksort.pdf) · [TeX](ranksort/ranksort.tex) | 2026-12-12 17:31:56 |

## Related topics

[Complexity theory and algorithms](../complexity-theory/README.md)
