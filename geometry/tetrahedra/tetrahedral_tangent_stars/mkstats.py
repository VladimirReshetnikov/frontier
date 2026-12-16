#!/usr/bin/env python3
"""Aggregate the logs of the 64 parts into stats.tex (cells above the cut are counted once)."""
import re, sys, glob, os
run = sys.argv[1]
def parse(fn):
    t = open(fn).read()
    d = {}
    m = re.search(r'nodes (\d+)\s+splits (\d+)\s+max depth (\d+)', t); d['nodes'], d['splits'], d['depth'] = map(int, m.groups())
    m = re.search(r'leaves: dual (\d+)\s+tree (\d+)\s+column (\d+)\s+F (\d+)\s+corner (\d+)\s+grouping (\d+)\s+symmetry (\d+)', t)
    d['dual'], d['tree'], d['col'], d['F'], d['corner'], d['group'], d['sym'] = map(int, m.groups())
    m = re.search(r'LP calls (\d+)\s+\(no certificate (\d+), rejected by the rigorous check (\d+)\)', t); d['lp'], d['lpfail'], d['verfail'] = map(int, m.groups())
    d['pass'] = 'PASS' in t
    m = re.search(r'elapsed (\d+) s, exit code (\d+)', t)
    d['time'] = int(m.group(1)) if m else 0; d['rc'] = int(m.group(2)) if m else 0
    return d
top = parse(os.path.join(run, 'top.out'))
parts = [parse(os.path.join(run, 'part_%d.out' % p)) for p in range(64)]
assert all(p['pass'] and p['rc'] == 0 for p in parts), 'some part did not pass'
tot = {}
for k in ('nodes', 'splits', 'dual', 'tree', 'col', 'F', 'corner', 'group', 'sym', 'lp', 'lpfail', 'verfail'):
    tot[k] = sum(p[k] - top[k] for p in parts) + top[k]
tot['depth'] = max(p['depth'] for p in parts)
tot['time'] = sum(p['time'] for p in parts)
leaves = tot['dual'] + tot['tree'] + tot['col'] + tot['F'] + tot['corner'] + tot['group'] + tot['sym']
assert leaves == tot['nodes'] - tot['splits'], (leaves, tot['nodes'] - tot['splits'])
assert tot['splits'] * 2 + 1 == tot['nodes'], 'binary tree count'
def fmt(n): return '{:,}'.format(n).replace(',', '\\,')
names = {'nodes': 'StatNodes', 'splits': 'StatSplits', 'depth': 'StatDepth', 'dual': 'StatDual', 'corner': 'StatCorner', 'group': 'StatGroup',
         'tree': 'StatTree', 'col': 'StatCol', 'F': 'StatF', 'sym': 'StatSym', 'lp': 'StatLP', 'verfail': 'StatVerFail', 'time': 'StatTime'}
with open(sys.argv[2], 'w') as f:
    for k, v in names.items(): f.write('\\newcommand{\\%s}{%s}\n' % (v, fmt(tot[k])))
    f.write('\\newcommand{\\StatMinPart}{%d}\n\\newcommand{\\StatMaxPart}{%d}\n' % (min(p['time'] for p in parts), max(p['time'] for p in parts)))
print(tot, 'leaves', leaves)
