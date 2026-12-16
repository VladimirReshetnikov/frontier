"""Examples from the manuscript. Run with python3 example.py."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent / "src"))
from ranksort import Version
from light import Light

v = Version.build([9, 2, 7, 2, 6, 1, 8, 4], bits=4)
ordered = v.sort(1, 7)
overlap = ordered.copy(src=1, dst=3, length=4)
clipped = overlap.clip(2, 7, 2, 5)
branch = ordered.reverse(0, 8)
for t in (v, ordered, overlap, clipped, branch):
    print(t.materialize())
assert clipped.stats(0, 8, 2, 5) == (5, 12)
assert clipped.stats(0, 8) == (8, 27)
assert clipped.smallest_sum(0, 8, 5) == 9
assert clipped.quantile(0, 8, 3) == 2
assert v.get(1) == 2 and ordered.get(1) == 1

a = [3, 6, 1, 10, 5, 8]
l = Light.build(a, bits=4, epoch=4)
for op in [('rev', 0, 4), ('rev', 2, 6), ('sort', 0, 4, False)]:
    l = l.edit(op)
assert [l.get(i) for i in range(6)] == [1, 5, 8, 10, 3, 6]
assert l.count_lt(0, 4, 5) == 1
print('OMv tile output', [int(l.get(2*i+1)>=6*i+3) for i in range(2)])
