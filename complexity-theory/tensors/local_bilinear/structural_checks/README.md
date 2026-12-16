# Independent exact structural checks

Run with Python 3.10 or later; only the standard library is used:

```bash
python verify_conditioning.py
```

The recorded output is in `checks.txt`. The run completed with **36,300 exact
assertions**, using `fractions.Fraction` throughout. This number counts the
assertions reported by the program, including separately reported vector and
coordinate comparisons; it is not a count of independent random instances.

The script checks:

- Every two-state single-symbol transition matrix over `{-1,0,1}`, at lengths
  zero through five and every ordered partition into blocks: 2,592 identities.
- Every pair of two-state binary transition matrices, selected by the parity
  of the three input symbols, on all length-two triple words: 16,384 identities.
- Eight complete transforms with signed rational matrices and signed rational
  input vectors, including two- and three-state machines and uneven blocks.
- A position-dependent word over a fixed palette of three signed rational
  transition tables, with all three-symbol words and all block partitions:
  2,048 identities.
- Direct graph contraction versus crossing-edge conditioning on paths,
  a triangle, isolated sites, and parallel edges: 1,672 kernel identities,
  plus three full four-site transforms (a path, cycle, and star).
- Binary finite-state encoding of rational tensor powers, including zero
  padding from dimension three to four and nine to sixteen: 12,416 kernel
  identities, 1,040 nonboundary-length rejection checks, and a complete
  padded transform compared with its original dimension-three tensor square.
- Crafted failures from omitting the boundary sum and reversing block order.
- The distinction between counting accepting runs and Boolean acceptance:
  the same all-one input arrays give `(64,64,64,64)` and `(16,16,16,16)`.

The script **does not implement the asymptotic tensor-rank algorithm**, search
for the decompositions used in the asymptotic existence proof, verify the
external tensor-rank theorem, or constitute a formal proof. Its purpose is
to test the exact conditioning and encoding identities on independently
enumerated finite examples.
