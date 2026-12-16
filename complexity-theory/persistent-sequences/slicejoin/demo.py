"""The paper's four-excerpt example and a retained branch."""
from deepjoin import DeepJoin
from slicejoin import SliceJoin, make_affine_sum_monoid
from ladder import Ladder

def demo(kind):
    m = make_affine_sum_monoid()
    a = kind.from_list(range(10), m)
    b = kind.from_list(range(10, 20), m)
    x, y, z = a.slice(1, 4), a.slice(6, 9), b.slice(3, 7)
    v = y.concat(z.reverse()).concat(x.apply_all((2, 1))).concat(y)
    assert v.query_range(3, 10) == 73
    assert v[0] == v[-3] == a[6] == 6
    expected = [6, 7, 8, 16, 15, 14, 13, 3, 5, 7, 6, 7, 8]
    assert v.to_list() == expected
    left, right = v.split_at(4)
    rotated = right.concat(left)
    assigned = v.apply_range(0, 4, (0, 9))
    assert rotated.to_list() == expected[4:] + expected[:4]
    assert assigned.to_list() == [9] * 4 + expected[4:]
    assert v.to_list() == expected and a.to_list() == list(range(10))
    print(kind.__name__, v.to_list(), v.query_range(3, 10))

if __name__ == '__main__':
    for kind in (SliceJoin, DeepJoin, Ladder):
        demo(kind)
