"""Soundness test of the certificates of the main run (M = 1000, same constants, pre-test on) on a
range where Tier A gives the exact calibers:  10^7 < D <= 1.4*10^8.
No field of the final list may be certified as having caliber > 1000."""
import subprocess, os, tempfile
tmp = tempfile.mktemp()
print(subprocess.run(['./tierB','10000000','140000000','1000',tmp,'1'], capture_output=True, text=True, check=True).stdout.strip())
kap = {}
for l in open('../data/caliber_le_1000.txt'):
    if l[0] == '#': continue
    D, k = l.split(); D = int(D)
    if 10000000 < D <= 140000000: kap[D] = int(k)
unc = set(int(l.split()[0]) for l in open(tmp)); os.remove(tmp)
print("fields with kappa<=1000 and 1e7 < D <= 1.4e8: %d ; wrongly certified: %d" % (len(kap), sum(1 for D in kap if D not in unc)))
