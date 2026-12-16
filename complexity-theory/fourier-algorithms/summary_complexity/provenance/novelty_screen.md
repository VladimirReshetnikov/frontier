# Prior-art screen and claim scope

## Objective

The user requested a new significant asymptotic algorithm or circuit result
building on the recent theorem repositories. The later message “new paper”
accompanied another prior manuscript, `dense_counts(2).zip`, which was included
in the comparison before the result was finalized.

## Sources inspected

- The supplied ProveIt theorem catalog and the six supplied paper packages.
- The relevant theorem index and recent transform packages in
  [VladimirReshetnikov/ProveIt](https://github.com/VladimirReshetnikov/ProveIt).
- The Fourier preprint and its scope document in
  [openai/math](https://github.com/openai/math), with the pinned source details
  recorded in `sources.md`.
- The exact counting/SAT scope in
  [anthropics/formal-math](https://github.com/anthropics/formal-math).
- Targeted repository and web searches around tensor transform classification,
  singular rank loss, precomputed linear summaries, low-rank corrections,
  batched Fourier circuits, and uniform column density.
- Recent primary transform and subset-convolution material, including the
  inspected Tomar manuscript
  [Lower bounds for inner product and Kronecker powers](https://aixiv.online/pdf/2612.01064).

This was a finite research screen. It does not establish global priority.

## Candidates deliberately excluded as already covered

1. A plain bounded invertible tensor-product square-root exponent is already
   covered by the earlier ProveIt tensor paper and recent transform literature.
2. The expression N + rank(T)*sqrt(number of mixing axes), for singular bounded
   square factors, and its logarithmic rank-loss threshold are already in the
   user's prior tensor-transform manuscript.
3. A straightforward ranked subset-convolution improvement was not retained
   as a new result after stronger recent bounds were encountered.
4. Dense structured permanent/HC computations and related tour multiplicity
   applications overlap with the newly supplied `dense_counts` paper and were
   not presented as new here.

## Statement retained

The retained result concerns a distinct resource: a small number of arbitrary
supplied scalar summaries of the current input. It proves a sharp surviving
input-mass law and combines it with the robust Fourier cost. This yields an
optimal online asymptotic tradeoff, a nonlinear preprocessing lower bound,
and explicit families reaching the Fourier floor with o(rank) summaries.

The inspected older singular-tensor classification does not state this
arbitrary-multiplicity summary law, the nonlinear advice extension, or the
specific entropy-controlled cache tradeoff. It also explicitly limits how
ambient-rank corrections can preserve the singular input term. The balanced
extension here measures correction rank against the surviving rank and uses
an attributed, established matroid condition to preserve that input cost.

## Conservative status

The delivered deductions have complete mathematical proofs relative to the
identified theorem inputs and have undergone separate internal AI-assisted
review passes. The finite reference checks passed. The new paper has not been
externally peer reviewed or formally verified, and the literature screen is
not exhaustive. It is a research manuscript with a proposed new theorem
family, not a certification of worldwide novelty.
