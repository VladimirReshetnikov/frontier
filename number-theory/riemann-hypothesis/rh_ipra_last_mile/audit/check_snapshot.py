"""Run with one argument, the directory of a Git checkout containing the named commit."""
import csv,sys,subprocess
from pathlib import Path
pin="3e8473d9eeee4a5a0fe6afef1e4db37556109035"
def git(*a):
    return subprocess.check_output(['git','-C',sys.argv[1],*a],text=True).strip()
if len(sys.argv)!=2:
    raise SystemExit('Usage: python3 audit/check_snapshot.py PATH_TO_RH_CHECKOUT')
root=Path(__file__).resolve().parent
with (root/'sources.tsv').open(encoding='utf8') as f:
    rows=list(csv.DictReader(f,delimiter='\t'))
for r in rows:
    x=git('rev-parse',pin+':'+r['path'])
    if x!=r['git_blob']: raise SystemExit('mismatch '+r['path'])
print(len(rows),'Git blob IDs match the specified revision.')
u=git('show',pin+':pra/Derivations/Lean/IPRADerivations.lean').splitlines()
for p in ['IPRADerivations.AnalyticNumberTheory.GRH.', 'IPRADerivations.AnalyticNumberTheory.GRH.Completion.','IPRADerivations.Algebra.FiniteSeries.']:
    print(p, sum(l.startswith('import '+p) for l in u))
print('This is a source check. Run Lake separately for kernel checking.')
