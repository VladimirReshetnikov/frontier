# Unknot recognition

[Library](../README.md) · [Archive registry](../REGISTRY.md) · [Results and proof checks](REVIEW.md)

How can an algorithm decide whether a knot diagram represents the unknot? These four studies examine diagram compilation, open resolutions, short products and balanced underpass blocks.

**Reading order.** The open-resolution paper cites the December 2 diagram compiler. The short-products paper then cites the open-resolution paper. The balanced-block paper develops a separate argument from ProveIt Report 39.

The tables below follow the subject matter. ZIP modification times are in Pacific time. See the [registry](../REGISTRY.md) for exact chronological order.

## Reports

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [Compiling knot diagrams into real equations](unknot_detection/README.md) | Encodes knottedness through SU(2) representations and sparse polynomial constraints, with a prototype compiler and a restricted two-meridian recognizer. | [PDF](unknot_detection/unknot_detection_report.pdf) · [TeX](unknot_detection/unknot_detection_report.tex) | 2026-12-02 09:50:15 |
| [Unknot recognition by counting open resolutions](unknot_trees/README.md) | Analyzes Khovanov complex algorithms using connected scans, sparse differentials, and the spanning tree count of a diagram’s checkerboard graph. | [PDF](unknot_trees/unknot_trees.pdf) · [TeX](unknot_trees/unknot_trees.tex) | 2026-12-12 17:37:52 |
| [Short products and unknot recognition](unknot_width/README.md) | Investigates quasipolynomial recognition on a restricted class and an open width condition involving meridian products during Reidemeister moves. | [PDF](unknot_width/unknot_width.pdf) · [TeX](unknot_width/unknot_width.tex) | 2026-12-12 18:18:14 |
| [Balanced underpass blocks for unknot recognition](unknot_balanced_blocks/README.md) | Studies how placing quaternion variables at block boundaries changes the cost of recognition in terms of crossings and visible overpasses. | [PDF](unknot_balanced_blocks/unknot_balanced_blocks.pdf) · [TeX](unknot_balanced_blocks/unknot_balanced_blocks.tex) | 2026-12-02 09:49:06 |

## Related topics

[X-ray tomography of knots and links](../geometry/tomography/README.md) · [Graph algorithms and exact counting](../complexity-theory/counting/graph-algorithms/README.md)
