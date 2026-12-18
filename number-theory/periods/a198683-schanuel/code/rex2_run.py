import sys, subprocess; sys.set_int_max_str_digits(0)
from param_engine import run
eng, levels, reps, counts, cbl, logs = run(13, 800, verbose=False)
args=[]
for j,p in [(449,90000),(1177,3000),(309,9000),(1209,9000),(2983,9000)]:
    args += [reps[13][j], str(p)]
    print("V13[%d] ="%j, reps[13][j], flush=True)
subprocess.run([sys.executable,"rex2.py"]+args)
