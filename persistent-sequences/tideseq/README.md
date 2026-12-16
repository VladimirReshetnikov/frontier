# TideSeq

A follow-up to SliceJoin exploring a different balance between persistence, indexed reads, arbitrary joins and updates at the two ends.

Read `tideseq.pdf` or build `tideseq.tex`. The paper contains proofs, two figures, benchmark tables, a worked example, limitations and the precise reference model of the lower bound. The file `src/tideseq.py` is the complete new implementation. It has no dependencies outside the standard library.

## Quick start

From the unpacked directory, using Python 3.10 or later with assertions enabled, run

```sh
make demo
make check
make summary
```

With no Make installed, set PYTHONPATH to the absolute path of the unpacked src directory. Run `python demo.py`, `python tests/check.py`, `python tests/clock.py` and `python tests/report.py`. In PowerShell the environment setting is `$env:PYTHONPATH = (Resolve-Path src).Path`. For exact reproduction of seeded test counts use CPython 3.12.16. The Makefile compares the results of deterministic checks with the archived output. It places new files under rerun by default. The full checks can take a minute or more. On systems with sha256sum, run `sha256sum -c SHA256SUMS` before making changes.

## Which interface to use

- TideTree is the direct tree. Use it when combining fragments in balanced rounds. A join of inputs with lengths within a factor of four touches a bounded number of pages. A direct endpoint change has the general edit bound.
- TideSeq adds two guarded ends and an immutable program that refreshes them. Use this when a bound on every individual end update matters. Creating the new end stacks after an arbitrary split or join can be costly.
- Call `with_ends()` to convert a direct tree into a scheduled sequence, or `as_tree()` to go back. Either conversion takes at most the general edit bound. A no-op conversion just returns the input.

Let H be log(n)/log(log(n)) for sufficiently large n. With k=0 the scheduled implementation has constant worst-case pushes and pops with logarithmic reads, joins and splits. With k=2 it has O(sqrt(H)) pushes and pops, O(H) reads and O(H^(3/2)) general edits. For k=1 the bounds are O(H), O(H) and O(H^2). Any integer k greater than zero is supported. The default is k=1. Pass `k=Cap(12)` to impose a fixed ceiling on the growth ratio between successive ranks. See Sections 11–13 for the general tradeoff, including what is and is not covered by the lower bound.

```python
from tideseq import TideTree, make_affine_sum_monoid
p = make_affine_sum_monoid()
a = TideTree.from_list(range(128), p, k=0)
b = TideTree.from_list(range(128, 256), p, k=0)
stream = a.concat(b).with_ends()
v = stream.push_left(9).apply_all((0, 5)).push_left(2).reverse()
popped, tail = v.pop_left()
assert popped == 5 and tail.measure_all() == 1282
assert stream.measure_all() == 32640
direct = tail.as_tree()
assert direct.to_list() == tail.to_list()
```

## API and assumptions

Use the same class, parameter and immutable policy instance for all compatible operands. Values, policy callbacks and tags should behave as immutable values. Use the factories, leaving all private fields and internal job objects untouched.

- `empty(policy, k)`, `from_list(items, policy, k)`, `len(t)`, `t[i]`, `to_list()`. Negative point indices count from the end. Out-of-range point access and popping from the empty sequence raise IndexError.
- `concat(other)`, `split_at(i)`, `slice(i, j)` and `replace(i, j, other)`. All ranges are half open. A split clamps the cut. Other range operations intersect with the domain except replace, which requires valid ordered endpoints.
- `push_left(x)`, `push_right(x)`, `pop_left()` returning (element, rest) and `pop_right()` returning (rest, element).
- `reverse()`, `apply_all(tag)`, `reverse_range(i, j)`, `apply_range(i, j, tag)`.
- `measure_all()`, `dual_summary()`, `query_range(i, j)` and `query_range_dual(i, j)`. A dual summary has fields size, fwd and rev.
- `equals_by_summary`, `substring_equals` and `is_palindrome` compare summaries. Use compatible inputs and valid endpoints. Sum equality cannot establish word equality. Hashes can collide.

ActedMonoid takes seven fields in the order m_id, m_combine(left, right), m_elem(value), a_id, a_compose(newer, older), a_apply_elem(tag, value), a_apply_summary(tag, length, summary). Section 2 states the required laws. Affine sums support assignment. Big-integer costs must be charged when arithmetic no longer fits a bounded number of words.

The upper bounds use abstract word operations with separately accounted reclamation. Python wall-clock latency also includes memory management. Each scheduled transfer tick executes at most 80 program transitions, each of which may open whole pages. That ceiling is independent of sequence length, while page width depends on the selected parameter.

## Tests and experimental data

| Driver in tests | File in results | Contents |
|---|---|---|
| check.py | check.json | Branching, ordered dual products, saved-job projection, shared towers and routing |
| clock.py | clock.csv | Whole-job lengths, deadlines and tick quotas across 5,000 epochs |
| upstream.py | upstream.txt | Both supplied DSD checks on the upstream class and the two new classes |
| paired.py | paired.csv | 256 retained edits and two reads per edit for mixed and push trajectories |
| assembly.py | assembly.csv | 128 fragments reduced by balanced joins with one point and one interval read |
| reads.py | reads.csv | Repeated calls from one retained bulk parent |
| report.py | report.txt | Medians and paired win counts recalculated from the archived CSV files |

All timing columns use microseconds per measured operation or per operation with its stated reads. The paper defines each label and timing boundary. The old implementations in comparison are the Python modules from the preceding SliceJoin package. They are only used in benchmarking. APFT and DSD are pinned to [ProveIt revision 734ca6d](https://github.com/VladimirReshetnikov/ProveIt/tree/734ca6d57353663146439e54b2dacb56b54c7079/docs/design/catenable-sequences). Their source files are not bundled.

To download the three pinned upstream files and execute fresh comparisons, run

```sh
make fetch
make compare
```

The downloader checks SHA-256 after converting CRLF to LF, trimming trailing whitespace at the file end and restoring a final newline. Alternatively supply a flat directory with the three files by basename using `make compare SJ_BASELINES=/absolute/path`. This command runs the upstream code, can take several minutes and leaves the original results untouched. The upstream harness adds a placeholder for an output-only chunk-count diagnostic to each new class during its test. All assertion logic is unchanged. Use `make upstream` to repeat just those checks.

## Recompiling the paper

Use `make paper` with Tectonic and an accessible TeX bundle. Alternatively run `xelatex -halt-on-error tideseq.tex` twice with a full TeX Live installation. The source includes all tables, diagrams and references. No external images, Python packages or bibliography tools are needed.
