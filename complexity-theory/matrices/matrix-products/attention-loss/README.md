# Exact scalar attention from losses to tied layers

[Matrix products](../README.md) · [Paper](papers/attention_loss_complexity.pdf) · [TeX](papers/attention_loss_complexity.tex) · [Theorem overview](../../../complexity-overview.pdf)

Choose the resource and input model first. Both studies ask how much computation one output number can require.

| Study | Start here | Main distinction |
| --- | --- | --- |
| 118 · One attention loss | [Sections 10 and 11](papers/attention_loss_complexity.pdf#page=16) | Fixed labels need a pole argument in the exp–log model. Variable labels permit a rank bound even with arbitrary bounded-arity C² gates. The same exponent covers batching and a Hessian-vector product. |
| 314 · Tied layers | [Theorems 1 and 2](papers/attention_loss_complexity.pdf#page=2) | A final token and a pooled output have different reachable rows. Look at Sections 8 and 9 for repeated temperatures, reflexive masks and sliding windows. |

For transferring the C² argument to scalar path statistics see [tree workloads](../../graph-matrices/tree_path_complexity/README.md) and [graphs with cycles](../../graph-matrices/cycle_rank_path_statistics/README.md). Exact arithmetic costs and the tolerance examples use different guarantees. Numerical substitutions for rectangular multiplication use the stated external formula.

[Manuscript guide](papers/README.md) · [Verification programs](verification/README.md) · [Related papers from the shared source](../../../../source-manifests/bundles/asymptotic_complexity_2026-12-02/README.md)
