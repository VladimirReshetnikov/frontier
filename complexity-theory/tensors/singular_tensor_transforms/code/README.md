# Exact reference compiler and verification

Run with Python 3.10 or later:

```sh
python verify.py
python taxonomy_check.py
```

No third-party packages are required. All calculations use `fractions.Fraction`
or exact arithmetic modulo an explicitly supplied small prime. The test seed is
fixed. Successful execution rewrites `checks.json` and `checks.txt` beside the
program.

The second command additionally checks the complete rectangular fixed-matrix
reduction and writes `taxonomy_checks.json` and `taxonomy_checks.txt`. It tests
all 673 nonzero binary matrices of shapes up to `3 by 3`, all 80 nonzero
`2 by 2` matrices over `F_3`, and 27 rational examples. It verifies tensor
multiplicativity of active-column counts, projective row counts and rank;
rectangular rank factorization; both geometric adapter cost formulas; and
lifting the reduced-core circuit to the original matrix without adding gates.
The latter includes matrices with zero columns, zero rows and repeated scaled
rows. Cases with an invertible reduced core are labeled separately, and no
elementary linear-size bound is asserted for that case.

## What is checked

- Gaussian elimination constructs `A = B C` and the adapters satisfying
  `D B = I`, `C E = I`, and `D A E = I`.
- An explicit binary weighted linear circuit compresses each tensor axis,
  applies the ordinary dense core, and expands the axes in reverse order.
  Its matrix is compared entry by entry with the independently formed dense
  Kronecker matrix.
- Independently compiled reverse adapters recover `I_J tensor core` from the
  full transform. Both singular and invertible cores with no zero columns occur.
- Examples include every rank-one `2 by 2` matrix over `F_3` with no zero
  column, every ordered pair of those matrices, rank-two `3 by 3` factors,
  factors of different sizes, rational factors, finite-field DFTs, a noncyclic
  Walsh transform, and factors having a zero row.
- Exact stage gate counts obey the shape bound
  `W_pi = N sum_j (2 r_i - 1 - r_i/q_i) product_previous(r/q)`.
  The bound is attained by an example with supplied dense rank factors.
  Sorting by `(2r - 1 - r/q)/(1-r/q)` is checked against every permutation
  for 104 deterministic test profiles. The uniform bound
  `W_pi <= (2 b^2 - 1)(N-R)` is checked as well.
- Random acyclic circuits, including zero coefficients and repeated wires,
  satisfy `gates >= active_columns(matrix) - rank(matrix)`. Simple sums attain
  equality. A diagonal projection exhibits why the no-zero-column hypothesis
  cannot be omitted from a dimension-based lower bound.
- The exact projective-column identity is tested against independently
  determined **minimum** gate complexities for all 4,096 matrices of shape
  `4 by 3` over `F_2`. Minimum costs come from exhaustive breadth-first search
  over all useful XOR-circuit wire sets on at most three inputs. The compiler
  also substitutes redundant inputs by zero and checks the claimed gate
  saving on actual circuits. A full-support rank-one block example realizes
  `N-R` aggregation gates plus a batch of ordinary core circuits exactly.

## Model and limits

Each charged gate produces `a*u + b*v` from two earlier wires. A readout may
select and scale a single wire, or output zero, without cost. Composing such
readouts is implemented by absorbing scalars into the next gate coefficients.
Wire permutations and fanout are free. Coefficients are fixed field constants.

The programs verify finite algebraic identities and the constructive reduction.
They do **not** implement the imported asymptotically fast Fourier algorithm,
test its asymptotic running time, or prove the external Fourier lower bound.
The core is deliberately evaluated by the ordinary dense matrix method.
No bit complexity or numerical stability claim is made.

`model.py` contains reusable matrix arithmetic, rank factorization, the circuit
builder, tensor-axis compilation, adapter compilation, exact scheduling bounds,
and small finite-field Fourier matrices. `verify.py` contains the independent
test families and produces the two reports.
