# Studies 307 and 308 · Optimal noisy recovery from pairings, tensors and polynomials

[Query complexity](../README.md) · [PDF](paper.pdf) · [TeX](paper.tex) · [Overview](../../../complexity-overview.pdf)

How many noisy field-valued answers are needed for exact recovery at a prescribed error? The paper compares fixed nonadaptive evaluations with arbitrary adaptive questions of the same length. Both have the same capacity, dispersion and logarithmic terms at positive dispersion. Decoding uses maximum likelihood and can require exponential time.

- **Study 308** develops the general argument in §§2–7. Over a fixed finite field and at fixed order or degree at least two, the result applies to tensor and polynomial subspaces of dimension at least a constant times the size of the full space. Product probes allow any fixed nonuniform additive noise. The full polynomial space requires aperiodic noise for exact identification. Section 7 identifies the exact ambiguity subgroup. See [Study 310](../sparse-rescaling/README.md) for quotient recovery and sparse rescalings.
- **Study 307** specializes the argument in §8 to alternating forms and simple graphs. Exact rank counts, finite bounds, a sorted-noise converse and integer certificates sharpen the general result. See the [pairing calculations and plot](pairings/README.md) for supporting files.
- **Study 308, Corollary 9.1** allows smaller families of tensors or polynomials. Let D be the base-q log of the family size. It suffices that D divided by n^(d−1) (log n)^b tends to infinity, where b is the exponent in the partition-rank theorem of Section 4. Each pair of messages must differ by a value outside the noise period group at some point. The uniform-prior rates hold for arbitrary such families. The maximum-error rates also hold when the number of distinct differences modulo invisible functions is at most a constant times the family size, as for additive cosets.
- **Section 9** also covers multipartite hypergraphs, Boolean polynomials, unequal tensor dimensions and adversarial errors.

## Supporting files

- [Code](code/README.md) and [evidence](evidence/README.md) cover the general likelihood, tensor and polynomial identities.
- [Build instructions](README.txt) and [checksums](SHA256SUMS.txt) cover the full package.
