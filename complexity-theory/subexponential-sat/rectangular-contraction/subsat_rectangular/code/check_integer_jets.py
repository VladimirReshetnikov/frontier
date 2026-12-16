"""Exact annulus quotas and small exhaustive checks of the original jet loss."""
from itertools import combinations_with_replacement
from collections import Counter
from fractions import Fraction


def optimal_profile(a, u, count):
    """Return exact minimum and a compressed list of balanced annulus masses."""
    if not (1 <= u <= a and count >= 1):
        raise ValueError("Require 1 <= u <= a and a positive integral mass")

    def quotas(j):
        m = [0]*u
        remaining = count
        tail = suffix = 0
        for i in reversed(range(u)):
            rhs = (j >> i) + a+1-i + tail
            lo,hi = 0,remaining+1
            while lo+1 < hi:
                b = (lo+hi)//2
                cost = sum(((b-1) >> d)+1 for d in range(a+1-i))
                if cost <= rhs:
                    lo = b
                else:
                    hi = b
            m[i] = lo
            remaining -= lo
            suffix += lo
            tail += suffix
        return remaining,tuple(m)

    lower,upper = -1,(a+1)*count
    while lower+1 < upper:
        mid = (lower+upper)//2
        if quotas(mid)[0]:
            lower = mid
        else:
            upper = mid
    return Fraction(upper,1<<a),quotas(upper)[1]


def val2(n):
    return (n & -n).bit_length()-1


def loss(a,q):
    """Use the Hermite coefficient at each active node, without subtree sums."""
    result = 0
    for t,count in q.items():
        i = val2(t)
        raw = (count-1)*(a+1-i)
        raw += sum(n*(val2(t-v)-val2(v)) for v,n in q.items() if t!=v)
        result = max(result,raw << i)
    return Fraction(result,1<<a)


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions to run exhaustions")
    cases = assignments = 0
    for a,limit in [(1,12),(2,8),(3,5),(4,3)]:
        for u in range(1,a+1):
            leaves = [t for t in range(1,1 << (a+1)) if val2(t)<u]
            below = []
            for count in reversed(range(1,limit+1)):
                best,quotas = optimal_profile(a,u,count)
                balanced = Counter(((2*k+1) % (1 << (a+1-i))) << i
                                   for i,m in enumerate(quotas) for k in range(m))
                assert sum(quotas)==count and loss(a,balanced)==best
                direct = None
                for multiset in combinations_with_replacement(leaves,count):
                    val = loss(a,Counter(multiset))
                    if direct is None or val < direct:
                        direct = val
                    assignments += 1
                below.append(direct)
                assert best==min(below)
                cases += 1
    print(f'{cases} optimum comparisons, {assignments} integer profiles')


if __name__=='__main__':
    check()
