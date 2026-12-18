import sys, csv
from collections import defaultdict, Counter
sys.set_int_max_str_digits(0); csv.field_size_limit(10**9)
from schanuel_a198683 import run
D = sys.argv[1]; prec=int(sys.argv[2])
eng, levels, reps, counts, cands, logs = run(12, prec, verbose=False)
rows = list(csv.DictReader(open(f"{D}/oeis_a198683_n_up_to_11.csv")))
by_n = defaultdict(set); st=Counter()
for r in rows: by_n[int(r['n'])].add(r['expr']); st[r['status']]+=1
print("csv status", st)
for n in range(1,12):
    a=set(reps[n]); b=by_n[n]
    if a!=b: print(n, len(a), len(b), "ours-csv", list(a-b)[:3], "csv-ours", list(b-a)[:3])
tsv = list(csv.DictReader(open(f"{D}/a198683-n12-candidates.tsv"), delimiter='\t'))
def blocks(lbl):
    b=defaultdict(list)
    for i,l in enumerate(lbl): b[l].append(i)
    return {frozenset(v) for v in b.values()}
A = blocks([c['key'] for c in cands])
ref = [t['strict_class'] for t in tsv]; ref[25]='split25'
R = blocks(ref)
print("ours =", len(A), "refined corpus =", len(R), "identical:", A==R)
