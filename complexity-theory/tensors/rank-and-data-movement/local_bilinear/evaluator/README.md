# Exact finite-certificate evaluator

This folder accompanies the mathematical argument for finite-state bilinear
transforms. It contains a practical **small-instance checker**, not an
implementation of the imported universal asymptotic-rank algorithm.

Run with Python 3.10 or newer, using only its standard library:

```sh
python verify.py
python demo.py
```

## Files and coverage

- `certificate_eval.py` validates exact rational rank decompositions and applies
  tensor products by serial recursive bilinear evaluation. It also implements
  prime-power evaluation, Newton lifting of denominator inverses, finite-state
  block tensors, boundary conditioning and coordinate regrouping.
- The three JSON certificates give rank three for truncated degree-one
  polynomial multiplication, a nontrivial rational rescaling of that
  decomposition, and rank two for XOR convolution. Each rank is an explicit
  upper bound; this program does not certify rank minimality.
- `verify.py` compares the recursive evaluator against a direct coefficient
  sum, checks modular reconstruction and rejected invalid certificates, and
  compares full blocked automaton transforms against direct matrix products.
- `demo.py` prints every input and output coefficient in a worked example.

For truncated multiplication the target is

```
c0 = a0*b0
c1 = a0*b1 + a1*b0
```

The rank-three decomposition uses the products `a0*b0`, `a1*b1` and
`(a0+a1)*(b0+b1)`. The rescaled certificate introduces denominators 2, 3 and
5 while keeping the tensor unchanged. Modulus 7 raised to a power of two
therefore permits every denominator inverse. A modulus sharing a factor with
a denominator is rejected.

## Finite-state compiler interface

`compile_boundary_plan(machine, n, block_length)` records the exact block
lengths and number of boundary-state assignments. `evaluate_automaton_blocked`
accepts optional certificates keyed by `(block_length,start_state,end_state)`.
Each supplied certificate is checked against the actual contracted block
tensor. Missing certificates receive the explicit dimension-squared slice
decomposition. This fallback proves correctness on finite examples; it does
not provide the paper's improved asymptotic rank.

The API accepts arbitrary fixed rational automata. A weighted automaton sums
the weights of runs. For a 0/1 language indicator, use a deterministic
automaton. The carry examples are deterministic: one accepts ordinary binary
addition modulo `2**n`, and the other also forbids consecutive carry bits.
Words are read from their low arithmetic bit to their high bit. Arrays are
indexed lexicographically by those word tuples.

## Metrics and limits

The reported peak is a count of logical numeric-array entries used by the
serial tensor-product recursion, including its two input arrays and returned
output. It excludes certificate storage, scalar temporaries, Python object
overhead, axis-permutation buffers and the outer automaton accumulator. For
the dimension-two product tests the peak is less than `6*N`. The whole
automaton routine still uses only a constant number of length-`N` arrays in
these examples, but its displayed metric is specifically for the inner
recursive evaluator and is not a measurement of resident memory.

Python integer arithmetic is used for verification. No benchmark in this
folder certifies the stated asymptotic bit bound. The archive does not supply
the enormous rank certificates whose existence is guaranteed by the imported
universal tensor-rank theorem, and does not run the diagonalized theoretical
compiler from the paper. Finite tests support the implementation of the
identities; the asymptotic claims require the paper proofs and external input.
