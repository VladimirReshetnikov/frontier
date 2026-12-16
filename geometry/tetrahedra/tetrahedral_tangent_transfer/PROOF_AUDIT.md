# Proof audit

## New exact computations

- Target theta = 162139/100000; strengthened depth gap e = 177/2500.
- Each rational box contains a real four-deficit domain; one fixed t is used on the full box. Bounding the three positive row factors and retaining the row sum gives a lower bound for the actual product of twelve gaps. The arithmetic-geometric mean across eight cycles gives the corner inequality.
- Tangent-plane inequalities at the actual depth contacts justify the positive floors. All rational comparisons for these floors and the variance bounds are checked by the program. Square roots are rounded upward by integer square root; coordinate upper bounds are verified by the strict AM-GM polynomial test.
- Full exact run: 5,949 nodes, 2,974 binary splits, 2,975 accepted leaves, maximum depth 23. Accepted choices t=0, 1/25, 2/25 appear on 43, 1,109, 1,823 leaves respectively. No floating-point acceptance and no unresolved boxes. The minimum surplus of the accepted lower-bound scores is greater than or equal to 147374/10^12.
- New transfer checks use exact positive margins for effective excursion contraction, elementary corners, uniform reflected budget, and mixed-volume quadratic defect contraction. The depth sum and old contact constraints are identical to the original retained-depth finite alternative. The minimum enclosure of K is never assumed to be a minimum enclosure of the auxiliary body B.

## Dependencies

- The retained-depth report supplies the corner/paired-excursion and pair-defect inequalities and Theorem 9.2, its fixed finite alternative. The geometric inequalities are reconstructed in the new paper. The old theorem is used as a previously certified lemma, with exact source and complete historical logs from both implementations. Original record/constant checks and file hashes passed on both attachments. The old full computational forest was not rerun here. The new proof would require its validity; a failure in it would invalidate this transfer.
- The reflected-budget report supplies the exact formula for V(K,P,-P/3). The new paper reproduces its derivation; no numerical certificate from that report is a premise.
- No claim of global priority, peer review, sharpness, or proof-assistant verification. The exact sharp bound remains open.
