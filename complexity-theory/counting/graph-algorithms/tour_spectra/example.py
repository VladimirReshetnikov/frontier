"""Reproduce the five-vertex example, including the frequency chain."""
from collections import Counter
from tour_lab import tours, pieces, hosts, firsts

n, r, q, d = 5, 4, 2, 4
arcs = [(i,j) for i in range(n) for j in range(n) if i != j]
G = {e:(7*k*k+3*k+1) % 13 for k,e in enumerate(arcs)}
for i in range(n):
    print(' '.join(f'{G.get((i,j),"-"):>2}' for j in range(n)))
F = pieces(n,G,r,q,basis=False)
Hs = hosts(F,r,d)
direct = list(tours(n,G))
via = [t for H in Hs for t in tours(n,{e:G[e] for e in H})]
print(f'{len(F)} pieces, {len(Hs)} hosts, at most {max(map(len,Hs))} arcs.')
print(f'{len(direct)} original tours, {len(via)} tour occurrences in the list.')
assert (len(F),len(Hs),max(map(len,Hs)),len(direct),len(via))==(254,465,9,24,307)
assert {a%q for T,a in direct} == {a%q for T,a in via}
for a,T in sorted(firsts(n,G,q).items()):
    print(f'Residue {a}, tour {T}, cost {sum(G[e] for e in T)}.')
    z = ()
    for _ in range(r):
        conditional = [M for M in F if set(z)<=set(M)]
        count = Counter(e for M in conditional for e in M)
        H = {e for e in G if d*count[e] >= len(conditional)}
        print(f'  {z=}, |F_z|={len(conditional)}, |H_z|={len(H)}, '
              f'frequencies {[count[e] for e in T]}')
        if set(T) <= H:
            break
        z += (next(e for e in T if e not in H),)
    else:
        raise AssertionError('frequency chain failed')

