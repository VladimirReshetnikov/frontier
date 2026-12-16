# Exact finite edit-distance certificates

## Reproduction

Run with Python 3.10 or later, without `-O`:

```
python code/verify_edit_certificates.py --bits 65536 --output checks
```

The optional `--compare-prefix /path/to/pi_binary.txt` checks that the independently recomputed bits agree with a supplied prefix. No downloaded digits, floating-point approximations to π, approximate equality tests, or probabilistic fingerprints are used.

## Certified digits

Machin's identity `π=16 arctan(1/5)−4 arctan(1/239)` is evaluated by exact integer enclosures at denominator `2^65600`. Each alternating-series term is enclosed by adjacent integers; the final alternating tail is enclosed with its known sign and magnitude less than one unit. The resulting interval has width 242,592 in these fixed-point units. Both endpoints give the same floor after division by `2^64`, certifying 65,536 fractional binary digits. The exact endpoint numerators are retained in `checks/pi_interval.json`.

The identity's tangent relation is checked using exact rational complex multiplication. Its branch follows from `0<4 arctan(1/5)−arctan(1/239)<4/5<π/2`.

The SHA-256 of the 65,536-character binary string **without its final newline** is:

`f426728af960c3643988599947be1c34fefdbb89345be29e889a8d72301162b9`

The recomputation matches the π prefix supplied in `pi_sparse_blocks(2).zip` exactly. That archive's file-level hash also counts the final newline, so its recorded file hash is different by design.

## General linear-complexity comparison

An edit-distance certificate consists of disjoint intervals `I_j` in the π prefix. Each interval is accompanied by a width `t_j` and a verified count of distinct length-`t_j` factors exceeding `C t_j`. Such a piece cannot occur in any finite or infinite word `v` with `p_v(t_j)≤C t_j`.

In any edit alignment from the π prefix to such a comparison word, each piece must have a deletion or substitution, or an insertion in its interior. Otherwise it appears as a contiguous exact factor of `v`. Since the pieces are disjoint, the edits charged to them are distinct. Thus their number is an unconditional finite lower bound on unit-cost Levenshtein edit distance. The comparison word may have arbitrary length.

The program greedily takes the earliest endpoint of the next forbidden piece, considering widths from 1 to 32. It then independently recounts the distinct factors of every recorded piece. This procedure is a certificate generator, not a proof that the resulting bound is the largest possible.

For the certified 65,536-bit prefix, the verified results are:

| Common factor-complexity bound | Minimum Levenshtein edits certified | Widths actually used |
|---|---:|---|
| `p_v(t)≤t` | 21,801 | 1 |
| `p_v(t)≤2t` | 4,653 | 3–8 |
| `p_v(t)≤3t` | 2,687 | 4–9 |
| `p_v(t)≤4t` | 1,870 | 5–9, 11 |
| `p_v(t)≤8t` | 825 | 6–10 |
| `p_v(t)≤16t` | 369 | 8–11 |
| `p_v(t)≤32t` | 167 | 10–11 |

Only the displayed widths need the comparison hypothesis; requiring the bound at all widths is a simpler sufficient condition. For instance, the first 65,536 bits of π cannot be changed into **any word of any length** satisfying the bound `p_v(t)≤2t` at widths 3 through 8 using fewer than 4,653 edits. Every substring of an infinite sequence with `p_v(t)≤2t` has the same upper bounds and is covered.

The full interval receipts are in `checks/linear_complexity_edit_certificates.json`. A piece is recorded as `[start_inclusive, stop_exclusive, width, distinct_factor_count]`, with zero-based fractional-bit indexing. The shorter summary is `checks/edit_certificate_summary.json`.

The same certificate also proves `edits+(R−1)≥J` if the comparison is a concatenation of `R` words each satisfying the complexity bound, because at most `R−1` clean pieces can cross boundaries between comparison models.

## Fixed-template comparison

All 65,505 binary factors of length 32 within the certified prefix are pairwise different, as checked by direct full-string equality. A comparison word of length 65,536 that has at most `K` length-32 block templates at some phase contains at least 2,047 complete aligned template blocks, uniformly over the phase. At most `K` can be clean in an edit alignment, since their images in π would otherwise repeat a 32-bit word. Hence at least `2047−K` edits are required.

This gives bounds 2,046, 2,045, 2,043, 2,031 and 1,983 for `K=1,2,4,16,64`, respectively. It applies in particular to the corresponding phase-flexible binary hierarchies; it needs their template property only at scale 32.

The program also implements the requested annular certificate under an assumed edit budget. For the two-template binary hierarchy and hypothetical budget `E≤2016`, it checks the distinctness of scale-32 target blocks at all starts up to `min(65536−32,2^(n+1)+2016)` for each used annulus `[2^n,2^(n+1))`. The nine annuli from `[128,256)` through `[32768,65536)` force respectively:

`1, 5, 13, 29, 61, 125, 253, 509, 1021`

distinct edits. Their sum is 2,017, contradicting the assumed budget. The single-scale bound 2,045 is stronger for this particular prefix; the annular computation directly exercises the moving-scale argument.

## Endpoint and cylinder denominator example

For the first 32 certified binary digits, the block integer is 608,135,816.
Its gcd with 2^32 is 8, so the exact left endpoint reduces to
76,016,977 / 536,870,912. Its additive order is 2^29. A fraction anywhere
inside the same half-open cylinder needs a much smaller denominator:
14,093 / 99,532 works and every smaller positive denominator fails. The
checking program exhausts those 99,531 denominators using only integer
comparisons. The receipt is `block_endpoint_example` in
`checks/edit_certificate_summary.json`. This is an exact finite example,
not an estimate of the asymptotic error term in either theorem.

## Scope

All numerical conclusions are exact statements about this finite prefix and the indicated comparison classes. They do not prove the curve-period Subspace Theorem, normality of π, an asymptotic edit rate, or high Kolmogorov complexity. The asymptotic proofs in the paper and these finite certificates have separate dependencies.
