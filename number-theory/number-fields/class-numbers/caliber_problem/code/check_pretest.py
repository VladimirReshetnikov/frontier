"""Soundness test of the analytic pre-test of tierB on real data, with M = 100.

In a scratch directory: generate the constants for M=100, compile tierB against them, and run it on
100000 < D <= 4000000 with and without the pre-test.  Compare with the exact calibers from tierA:
no field with kappa <= 100 may be certified, and every certified field must have kappa > 100."""
import os, shutil, subprocess, sys, tempfile
here = os.path.dirname(os.path.abspath(__file__))
tmp = tempfile.mkdtemp()
env = dict(os.environ, PYTHONPATH=here)
subprocess.run([sys.executable, os.path.join(here,'make_constants.py'), '100'], cwd=tmp, env=env, check=True, capture_output=True)
shutil.copy(os.path.join(here,'tierB.c'), tmp)
subprocess.run(['gcc','-O2','-fopenmp','-o','tierB100','tierB.c','-lm'], cwd=tmp, check=True)
subprocess.run([os.path.join(here,'tierA'),'4000000','60000',os.path.join(tmp,'A.txt')], check=True, capture_output=True)
for pre in ('0','1'):
    out = subprocess.run(['./tierB100','100000','4000000','100','unc%s.txt' % pre, pre], cwd=tmp, check=True, capture_output=True, text=True).stdout
    print(out.strip().replace('\n','\n   '))
kap = dict(tuple(map(int,l.split())) for l in open(os.path.join(tmp,'A.txt')))
unc = [dict(tuple(map(int,l.split())) for l in open(os.path.join(tmp,'unc%s.txt' % p))) for p in ('0','1')]
rng = [D for D in kap if 100000 < D <= 4000000]
small = [D for D in rng if kap[D] <= 100]
for p in (0,1):
    wrong = [D for D in small if D not in unc[p]]
    print("pre-test %s: fields with kappa<=100 in range: %d, wrongly certified: %d; partial sums exceeding kappa: %d"
          % ('on' if p else 'off', len(small), len(wrong), sum(1 for D in unc[p] if unc[p][D] > kap[D])))
shutil.rmtree(tmp)
