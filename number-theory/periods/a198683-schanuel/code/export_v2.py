"""Export the n >= 13 results of the parametric engine (param_engine.py)."""
import sys, json, time, os, resource
sys.set_int_max_str_digits(0)
from param_engine import run, certify_keys, certify_monomials, infinite_unknowns, unP
OUT = sys.argv[1]; NMAX = int(sys.argv[2])
os.makedirs(OUT, exist_ok=True)
t0 = time.time()
eng, levels, reps, counts, cbl, logs = run(NMAX, 800, verbose=False)
t_engine = time.time() - t0
def kstr(K):
    q0, qv = K
    parts = [f"{q0}*L"] if q0 else []
    for j, q in qv:
        if j >= 0: parts.append(f"{q}*B{j}")
        else:
            jm, a = unP(j); parts.append(f"{q}*mu{jm}*B{a}")
    return " + ".join(parts) or "0"
summary = {"engine_seconds_to_nmax": round(t_engine, 1), "maxrss_MB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024, "levels": {}}
for n in range(1, NMAX + 1):
    row = {"formal_classes": counts[n]}
    if n >= 2: row["candidates"] = len(cbl[n])
    if n >= 13:
        U = []; certify_keys(eng, levels[n], U)
        pairs = []; seen = set()
        for K, K2 in U:
            if (K2, K) in seen: continue
            seen.add((K, K2)); pairs.append((K, K2))
        row["undecided_key_pairs"] = len(pairs)
        row["undecided_pairs_with_nonfinite_enclosure"] = sum(1 for p in pairs if infinite_unknowns(eng, [p[0][1], p[1][1]]))
        with open(f"{OUT}/n{n}_undecided_pairs.tsv", "w") as f:
            f.write("rep1\trep2\tkey1\tkey2\tunknowns\n")
            for K, K2 in pairs:
                i, i2 = levels[n].index(K), levels[n].index(K2)
                js = sorted({unP(j)[0] for j, _ in K[1] + K2[1] if j < 0})
                f.write(f"{reps[n][i]}\t{reps[n][i2]}\t{kstr(K)}\t{kstr(K2)}\t{','.join(f'mu{j}' for j in js)}\n")
    summary["levels"][n] = row
M = []; npar, nmono = certify_monomials(eng, M)
summary["monomials_with_unknowns"] = npar; summary["monomials_total"] = nmono
summary["undecided_monomial_coincidences"] = len(M)
summary["unknowns"] = len(eng.mu)
summary["unknowns_nonfinite_enclosure"] = sum(1 for u in eng.mu if not u["ball"].is_finite())
with open(f"{OUT}/unknowns_upto_n{NMAX}.tsv", "w") as f:
    f.write("mu\tlevel\tindex\trep_of_base\tenclosure_of_mu\n")
    for j, u in enumerate(eng.mu):
        n, i = u["node"]
        f.write(f"mu{j}\t{n}\t{i}\t{reps[n][i]}\t{u['ball'].str(8)}\n")
for n in (13, 14):
    if n <= NMAX:
        with open(f"{OUT}/n{n}_classes_formal.tsv", "w") as f:
            f.write("class\trepresentative\tkey\tmembers(k,ia,ib)\n")
            mem = {}
            for (k, ia, ib, key, new) in cbl[n]:
                mem.setdefault(key, []).append(f"{k},{ia},{ib}")
            for c, K in enumerate(levels[n]):
                f.write(f"{c}\t{reps[n][c]}\t{kstr(K)}\t{';'.join(mem[K])}\n")
summary["total_seconds"] = round(time.time() - t0, 1)
json.dump(summary, open(f"{OUT}/summary_v2_n{NMAX}.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
