# Exact reference artifacts

These files use Python 3.10 or later and only the standard library.

Run the finite checks from this directory:

```sh
python verify.py --json checks.json
```

`summary_transforms.py` implements the following exact operations:

- A partition of the raw inputs into nonempty groups, offline caching of the
  largest groups, and a batched Walsh transform of the resulting group sums.
- A small explicit matrix implementation against which that circuit is checked.
- The groups of `C^{tensor s} tensor I_{2^t}`, where
  `C = [[1, 1, 0], [0, 0, 1]]`. A group with label `y` has size
  `2^{s-popcount(y)}`, repeated `2^t` times.
- The exact residual input mass after any number of groups are cached, computed
  from binomial levels without enumerating all groups. The duplication
  multiplicity is adjustable, including the paper's explicit `d=31` example.
- Incremental maintenance of the cache after a point update, with at most one
  additional field addition beyond updating the raw data itself.
- Enumeration of every subspace of `F_3^H` for the small dimensions used in the
  checks, and membership tests for independent column groups.
- All Boolean-subcube marginals with exactly `3^m - 2^m` binary additions.
  The code also checks projective row counts of expansion and duplication
  examples with the same raw dimensions and rank.
- The balanced singular kernel
  `A = [[1,1,0], [0,1,1], [1,2,1]]`, factored as `A=B*C`, with exact tensor
  implementations over the integers, `F_3`, and `F_5`. Its compression and
  expansion together use exactly `3*(N-R)` binary linear gates; the middle
  classical Walsh backend uses `R*t` gates.

The `d=31` checks certify the strict exponent inequalities using the integers

```
5^5 * 31^3 < 2^22 * 3^3
5^5        < 2^7  * 3^3
```

No floating-point estimate is used to certify either sign. The report also
contains exact binomial-tail identities for the cutoff `floor(2*s/5)` and
finite integer checks of the corresponding tail bounds. The input-mass tail
has bias `1/32`, whereas the fraction of cached groups has bias `1/2`.

## What the circuit counter measures

A gate computes a fixed weighted sum of two available scalar values. Reuse,
fan-out, coordinate access, and scaled output readouts are free. Offline
preparation of the supplied cache values is excluded from the online count.
For the implemented circuit, uncached group aggregation costs

```
residual_input_mass - number_of_uncached_groups
```

gates. The classical Walsh backend costs exactly `H*t` further gates.

The backend is the ordinary butterfly algorithm. It does **not** implement the
imported asymptotically faster circuit of size `H*t^{1/2+epsilon}`. Consequently,
these files check the grouping, caching, and algebraic reductions; their running
times are not experiments establishing the manuscript's asymptotic upper bound.

The matrix lower bounds concern fields of characteristic different from two.
The reference arithmetic uses integers, `F_3`, and `F_5`. Some helper functions
allow `t=0` to check algebraic boundary cases, but the lower bound containing
the full residual input mass requires `t>=1`.

## Coverage

`verify.py` checks every cache budget for fixed deterministic small grouped
instances, direct Kronecker matrix identities, all cache budgets on small
binomial profiles, exact boundaries on very large implicit profiles, every
linear subspace in dimensions one through four over `F_3`, and every Boolean
subcube for several small integer inputs. Additional checks cover cache point
updates, the balanced kernel's Fourier coordinate minors, its Cartesian column
bases with equal inclusion frequencies, and the column-density inequality on
all small subsets and subspaces over `F_3` and `F_5`. The output report records exact
numbers of checks. This is finite verification of the supplied identities,
not a formal proof or an independent replay of external theorem packages.
