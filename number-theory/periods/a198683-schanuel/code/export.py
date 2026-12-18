"""Write the certificate tables and summary statistics."""
import sys, csv, json, os
from collections import defaultdict, Counter
sys.set_int_max_str_digits(0); csv.field_size_limit(10**9)
from fractions import Fraction as F
from schanuel_a198683 import run, ring_to_str
D, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
eng, levels, reps, counts, cands, logs = run(12, 800, verbose=False)
_, _, _, c400, k400, _ = run(12, 400, verbose=False)
_, _, _, c2000, k2000, _ = run(12, 2000, verbose=False)
same = [c['key'] for c in cands] == [c['key'] for c in k400] == [c['key'] for c in k2000]
def keystr(k):
    q0, qv = k
    return f"exp({q0}*L" + "".join(f" + {q}*B{j}" for j, q in qv) + ")"
tsv = list(csv.DictReader(open(f"{D}/a198683-n12-candidates.tsv"), delimiter='\t'))
cls = {}; order = []
for i, c in enumerate(cands):
    if c['key'] not in cls: cls[c['key']] = len(cls); order.append(i)
with open(f"{OUT}/n12_candidates_formal.tsv", "w") as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(["idx","k","ia","ib","expression","formal_class","corpus_strict_class","creates_generator","value_key","exponent_formal","Re_E","Im_E"])
    for i, c in enumerate(cands):
        e = eng.ring_num(c['E'])
        expr = f"({reps[c['k']][c['ia']]}^{reps[12-c['k']][c['ib']]})"
        w.writerow([i, c['k'], c['ia'], c['ib'], expr, cls[c['key']], tsv[i]['strict_class'], int(c['new']), keystr(c['key']),
                    ring_to_str(c['E'], 50), e.real.mid().str(15, radius=False), e.imag.mid().str(15, radius=False)])
with open(f"{OUT}/n12_classes_formal.tsv", "w") as f:
    w = csv.writer(f, delimiter='\t'); w.writerow(["formal_class","size","members","value_key"])
    mem = defaultdict(list)
    for i, c in enumerate(cands): mem[cls[c['key']]].append(i)
    for k, ci in cls.items(): w.writerow([ci, len(mem[ci]), " ".join(map(str, mem[ci])), keystr(k)])
with open(f"{OUT}/generators.tsv", "w") as f:
    w = csv.writer(f, delimiter='\t'); w.writerow(["generator","created_at_level","created_at_candidate","formal_definition"])
    for j, (g, node) in enumerate(zip(eng.gens, eng.gen_node)):
        w.writerow([f"B{j}", node[0], node[1], ring_to_str(g, 50)])
with open(f"{OUT}/levels_1_to_11.tsv", "w") as f:
    w = csv.writer(f, delimiter='\t'); w.writerow(["n","index","expression","value_key","Log_L_coefficient","branch_margin_pi"])
    marg = dict(eng.margins)
    for n in range(1, 12):
        for j, k in enumerate(levels[n]):
            lg = logs.get(k)
            w.writerow([n, j, reps[n][j], keystr(k), lg[1] if lg else "", marg.get((n, j), "exact" if lg else "")])
mem = Counter(c['key'] for c in cands)
rou = {n: sum(1 for k in levels[n] if not k[1]) for n in levels}
stats = dict(counts=counts, generators=len(eng.gens), keys_identical_at_prec_400_800_2000=same,
             counts_400=c400, counts_2000=c2000,
             logs_certified=len(eng.margins), min_branch_margin=min(m for _, m in eng.margins),
             root_of_unity_values_per_level={n: rou[n] for n in rou},
             root_of_unity_values=[(n, j, reps[n][j], str(levels[n][j][0])) for n in levels for j, k in enumerate(levels[n]) if not k[1]],
             max_terms_in_exponent=max(c['nterms'] for c in cands),
             class_size_distribution=dict(sorted(Counter(mem.values()).items())),
             n12_merged_candidates=len(cands) - len(mem))
json.dump(stats, open(f"{OUT}/summary.json", "w"), indent=1, default=str)
print(json.dumps(stats, indent=1, default=str)[:2500])
