# SliceJoin

These are executable research implementations of fully persistent measured sequences. The paper derives the bounds, including the assumptions on references and immutable arrays needed for the converse. It gives a direct comparison to the ProveIt catenable-sequences programs. No change to an external repository is required.

## Start here

Read `slicejoin.pdf`. Its self-contained source is `slicejoin.tex`. Sections 4–8 prove the fixed-depth construction. Sections 9–10 contain the lower bound. Sections 14–18 compare specific programs and discuss memory. Section 19 walks through the example.

The implementations need Python 3.10 or newer and only the standard library. The supplied results used CPython 3.12.16, x86-64, with assertions enabled. Use that version for the most direct reproduction, especially of pseudorandom test counts. From the unpacked directory on a POSIX system, run

```sh
make demo
make check
make summary
```

Without Make, set `PYTHONPATH` to the absolute path of the unpacked `src` directory and run the scripts using Python. PowerShell users can run `$env:PYTHONPATH = (Resolve-Path src).Path` and then `python demo.py`. Leave assertions enabled. The offline test scripts are `tests/verify.py`, `tests/deep_check.py`, `tests/ladder_check.py`, `tests/retention.py` and `tests/summary.py`. The Makefile compares deterministic JSON results with the originals and puts new output in `rerun/`. Exact byte counts and timings depend on the Python runtime and machine. Run `sha256sum -c SHA256SUMS` before changing the contents to verify the archive.

## Choosing a class

| Module | Class | Construction | Main tradeoff |
|---|---|---|---|
| slicejoin | SliceJoin | SliceJoin.from_list(items, policy) | Two levels. Short read path and constant-time views |
| deepjoin | DeepJoin | DeepJoin.from_list(items, policy, depth=3) | Extra fixed levels. Best measured large mixed histories at depth three among the paired variants |
| ladder | Ladder | Ladder.from_list(items, policy, d=3) | Variable height. Stronger edit bounds and linear reachable storage per version |

A fixed number of levels excludes level zero, which holds raw values. Choose the class, policy instance and depth or parameter once per compatible family. All roots are immutable. Old roots can be retained, branched, joined in arbitrary order and reused as both inputs. Elements and policies must also be immutable in use.

```python
from deepjoin import DeepJoin
from slicejoin import make_affine_sum_monoid

m = make_affine_sum_monoid()
x = DeepJoin.from_list([1, 2, 3, 4, 5], m)
left, right = x.split_at(2)
y = right.reverse().concat(left.apply_all((2, 1)))
assert y.to_list() == [5, 4, 3, 3, 5]
assert x.query_range(1, 4) == 9
assert y.query_range(1, 4) == 10
```

## Public methods

- `empty`, `from_list`, `len(t)`, `t[i]`, `to_list()`. Indexed reads accept Python negative indices and raise IndexError out of bounds.
- `split_at(i)`, `slice(i,j)`, `concat(other)`, `replace(i,j,other)`. The half-open interval is clipped to the domain except that replace requires valid ordered endpoints. A split clamps the cut. Empty sequences and self-joins work.
- `push_left(x)`, `push_right(x)`, `pop_left()` returning (element, rest), and `pop_right()` returning (rest, element). Popping an empty sequence raises IndexError.
- `reverse()`, `apply_all(tag)`, `reverse_range(i,j)`, `apply_range(i,j,tag)`.
- `measure_all()`, `dual_summary()`, `query_range(i,j)`, `query_range_dual(i,j)`. A dual summary has size, fwd and rev fields. Empty products return the policy identity.
- `is_palindrome`, `substring_equals` and `equals_by_summary` compare measures. Use matching policies and valid endpoints. These methods are exact for a faithful measure. Sums cannot detect order. Fingerprints have collisions. Check the actual elements if exact equality matters.
- SliceJoin and DeepJoin expose `chunk_count()` for the visible outer pieces and `compact()` to rebuild only the visible cells. A small nonempty slice can otherwise keep a large parent alive. Ladder stores whole subtrees and does not require compaction.

Define a custom policy with `slicejoin.ActedMonoid`. The measurement fields are m_id, m_combine(left, right) and m_elem(value). The remaining fields are a_id, a_compose(newer, older), a_apply_elem(tag, value) and a_apply_summary(tag, length, measure). Actions must respect products with lengths and commute with uniform reversal. The affine sum policy handles constant assignments. The fixed-base fingerprint stores its base power with its value. The exact base-13 policy in the tests uses growing integers and is solely an oracle. Unit-cost bounds require bounded-size policy operations and words large enough for addresses, lengths, arithmetic and masks.

## Repeating repository comparisons

The archive contains new programs, harnesses and observations. It omits the upstream sources. To download just the comparison modules and test file, use

```sh
make fetch
make verify-upstream
make compare
```

The Python downloader pins [ProveIt revision 734ca6d](https://github.com/VladimirReshetnikov/ProveIt/tree/734ca6d57353663146439e54b2dacb56b54c7079/docs/design/catenable-sequences) and checks each normalized SHA-256 digest. It maps CRLF to LF, strips trailing whitespace at the file end and appends one newline. You can also supply a directory of the five files, flattened to their basenames, using `make compare SJ_BASELINES=/absolute/path`. The comparison imports and executes the verified Python modules. The full timing run can take several minutes. It reruns verify-upstream and preserves the original results. A separate `make check` does not use the network or the upstream files.

## Results and methods

| File in results | Driver in tests | Interpretation |
|---|---|---|
| validation.json | verify.py | Ordered products, branching, exhaustive short compositions and page audits |
| deep.json | deep_check.py | Higher-depth audits and sparse directory checks |
| ladder.json | ladder_check.py | Balance, values, shared towers and overflow regression |
| retention.csv | retention.py | Current traced allocation bytes after collection, with the policy outside the trace |
| upstream.txt | repository_check.py | Original DSD tests and class substitution |
| work.csv | repository_check.py --counters | Lift and binary product counts, outside the timer |
| cross_scale.csv | cross_scale.py | Both orders of independent n and n/16 roots. Counters are separate from observed join timing |
| compare.csv | compare.py | Operations from a single retained parent. Build in ms and operations in microseconds |
| history.csv | history.py | Three runs of 128 edits plus one point and one interval read per edit. All roots retained |
| companion.csv | companion.py | Ladder using the fixed-parent and 128-edit drivers |
| deep_times.csv | deep_times.py | Depths three and four using the same drivers |
| repeat.csv | repeat.py | Shuffled order for seven seeds per size. Each measured history has 256 mixed edits plus both reads |
| Console output | summary.py | Recomputes medians, paired wins and selected work-count checks |

SJ means depth two. SJ3 and SJ4 mean depths three and four. DSD, APFT, LLFD and AFSD are identified in Section 16. An empty timing field denotes an omitted operation. Results include Python allocation effects and ordinary runtime variability. The early two-level timing runs preceded a constant-time guard against cross-class concatenation. The guard leaves the tested valid operations unchanged semantically. A speed ratio from one machine is not a portability guarantee.

## Paper build

Run `make paper` with Tectonic and an accessible TeX bundle. An alternative is two runs of `xelatex -halt-on-error slicejoin.tex` with a full TeX Live installation. No external figures, generated tables or bibliography program are needed. The paper uses Latin Modern and TikZ. The distributed PDF is already compiled.

## Optimality at the Ladder edit budget

The [paper](slicejoin.pdf) proves a tail bound for the shortest path from a balanced root to a uniformly chosen opaque atom. With a fixed polynomial saving in join writes, mean access needs at least double-logarithmic order. Ladder attains this order. The construction pays for immutable arrays at allocation and assumes references cannot be forged.
