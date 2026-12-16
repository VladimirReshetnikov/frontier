"""Spot check of the Tier A list: recompute kappa(D) one discriminant at a time (cycles.c, mode 2)
for a random sample of listed fields and of unlisted fundamental discriminants <= X0."""
import random, subprocess, sys
sys.path.insert(0,'.')
from ref_small import is_fund
M, X0 = 1000, 400000000
random.seed(20261128)
kap = {}
for l in open('../data/tierA_kappa_le_%d.txt' % M):
    D, k = l.split(); kap[int(D)] = int(k)
listed = random.sample(sorted(kap), 400) + sorted(kap)[-40:]
unlisted = []
while len(unlisted) < 300:
    D = random.randrange(5, X0+1)
    if D not in kap and is_fund(D): unlisted.append(D)
# also the fundamental discriminants just above the largest listed one
D = max(kap) + 1
while len(unlisted) < 340:
    if is_fund(D) and D not in kap: unlisted.append(D)
    D += 1
out = subprocess.run(['./cycles','2'], input=''.join('%d 0\n' % D for D in listed+unlisted), capture_output=True, text=True).stdout
res = dict(tuple(map(int,l.split())) for l in out.splitlines())
bad1 = [D for D in listed if res[D] != kap[D]]
bad2 = [D for D in unlisted if res[D] <= M]
print("listed sample: %d checked, %d disagree;  unlisted sample: %d checked, %d with kappa<=%d" % (len(listed), len(bad1), len(unlisted), len(bad2), M))
print("smallest kappa among the unlisted sample:", min(res[D] for D in unlisted))
