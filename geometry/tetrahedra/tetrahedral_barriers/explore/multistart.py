import sys, numpy as np
from scipy.optimize import minimize
from model import I4, tree_sum, decode, lp_value
from model2 import lp_value2
def encode(G):
    u = []
    for i in I4:
        js = [j for j in I4 if j != i]
        w = G[i, js] / G[i, js].sum()
        a = w[0]; b = w[1] / (1 - a)
        u += [a, b]
    return np.array(u)
def val(u, use65):
    u = np.clip(u, 1e-4, 1 - 1e-4)
    Pm = decode(u); S = (tree_sum(Pm) / 64) ** (1 / 3)
    return lp_value2(S * Pm, False, use65)
if __name__ == '__main__':
    use65 = sys.argv[1] == '1'; n = int(sys.argv[2]); seed = int(sys.argv[3])
    rng = np.random.default_rng(seed)
    starts = [encode(np.load(f)) for f in sys.argv[4:]]
    best = []
    for t in range(n + len(starts)):
        if t < len(starts): u0 = starts[t]
        else:
            # random near-symmetric start with random spread
            sp = rng.choice([0.05, 0.15, 0.3, 0.5])
            G = np.exp(rng.normal(0, sp, (4, 4))); np.fill_diagonal(G, 0)
            u0 = encode(G)
        r = minimize(val, u0, args=(use65,), method='Nelder-Mead', options={'xatol': 1e-9, 'fatol': 1e-11, 'maxiter': 6000, 'maxfev': 6000})
        best.append((r.fun, r.x))
    best.sort(key=lambda z: z[0])
    print('use65', use65, 'lowest values', [round(b[0], 5) for b in best[:12]])
    u = np.clip(best[0][1], 1e-4, 1 - 1e-4); Pm = decode(u); S = (tree_sum(Pm) / 64) ** (1 / 3); G = S * Pm
    np.set_printoptions(precision=5, suppress=True, linewidth=140)
    H, d = lp_value2(G, True, use65)
    print('H', H, 'S', S, 'F', d['F'], 'D', np.array(d['D']), 'D65', d['D65']); print(G); print('slacks', d['s'])
    np.save('ms_%d_%d.npy' % (use65, seed), G)
