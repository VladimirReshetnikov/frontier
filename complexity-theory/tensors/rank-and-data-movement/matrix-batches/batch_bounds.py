"""Enclose the two asymptotic circuit growth rates for a batch of matrix products.

Requires Python 3.11+ with the standard decimal module.
Run with no arguments to reproduce the example, or try
    python batch_bounds.py --mesh 128 32,32,1 32,1,32 1,32,32
Each positional argument gives a,b,c for a product of shapes (a,b) and (b,c).
This program implements the dyadic angle grid described in matrix_batches.tex.
"""
import argparse
from decimal import Decimal as D, Context, ROUND_FLOOR, ROUND_CEILING, localcontext

down = Context(prec=42, rounding=ROUND_FLOOR)
up = Context(prec=42, rounding=ROUND_CEILING)
nearest = Context(prec=48)


def monotone(fn, x):
    """Enclose a correctly rounded monotone function. 'fn' uses 48 digits."""
    return (down.next_minus(fn(x[0])), up.next_plus(fn(x[1])))


def weights(mesh):
    """All cos²(k*pi/(2*mesh)) by half angles and reflection."""
    zero, one, half = (D(0),)*2, (D(1),)*2, (D('0.5'),)*2
    values = [one, zero]
    while len(values) <= mesh:
        m = len(values)-1
        first = []
        for pair in values[:m]:
            lo, hi = monotone(nearest.sqrt, pair)
            first.append((down.divide(down.add(1, lo), 2),
                          up.divide(up.add(1, hi), 2)))
        values = first + [half] + [(down.subtract(1, hi), up.subtract(1, lo))
                                  for lo, hi in reversed(first)]
        values[0], values[-1] = one, zero
    return values


def bounds(batch, mesh):
    if mesh <= 0 or mesh & (mesh-1):
        raise ValueError('mesh must be a positive power of two')
    if not batch or any(len(t) != 3 or min(t) <= 0 for t in batch):
        raise ValueError('supply at least one triple of positive integers')
    w = weights(mesh)
    sides = set(x for t in batch for x in t)
    log_side = {n: monotone(nearest.ln, (D(n), D(n))) if n > 1 else (D(0),)*2
                for n in sides}
    lookup = {}
    for n, (a, b) in log_side.items():
        lookup[n] = [monotone(nearest.exp, (down.multiply(a, l), up.multiply(b, h)))
                     for l, h in w]
    # A maximizing angle has a grid point within pi/mesh on each axis.
    # The multiplicative loss is at most exp(3*pi²*ln(max side)/(4*mesh²)).
    err = up.divide(up.multiply(15, log_side[max(sides)][1]), 2*mesh**2)
    factor = up.next_plus(nearest.exp(err))
    sums, peaks = [], []
    for side, ctx in enumerate((down, up)):
        val = {n: [p[side] for p in line] for n, line in lookup.items()}
        tables = [(val[a], val[b], val[c]) for a,b,c in batch]
        individual = [D(0)] * len(batch)
        best = D(0)
        with localcontext(ctx):
            for i in range(mesh+1):
                for j in range(mesh+1-i):
                    k = mesh-i-j
                    acc = D(0)
                    for pos, (a,b,c) in enumerate(tables):
                        value = a[i] * b[j] * c[k]
                        individual[pos] = max(individual[pos], value)
                        acc += value
                    best = max(best, acc)
            sums.append(sum(individual))
            peaks.append(best)
    s = sums[0], up.multiply(sums[1], factor)
    p = peaks[0], up.multiply(peaks[1], factor)
    ratio = (max(D(1), down.divide(s[0], p[1])),
             min(D(len(batch)), up.divide(s[1], p[0])))
    return s, p, ratio


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mesh', type=int, default=256)
    parser.add_argument('triples', nargs='*')
    args = parser.parse_args()
    batch = [tuple(map(int, t.split(','))) for t in args.triples]
    if not batch:
        q = 1024
        batch = [(q,q,1), (q,1,q), (1,q,q)]
    print('Products', batch)
    for label, pair in zip(('S','P','S/P'), bounds(batch, args.mesh)):
        print(label, '[', pair[0], ',', pair[1], ']')
