"""Assemble the final lists and the numbers quoted in the paper.

Inputs (written by run_all.sh):  ../data/tierA_kappa_le_M.txt, ../data/tierB_uncertified.txt, ../data/run_log.txt
Outputs: ../data/caliber_le_M.txt, caliber_counts.txt, class_number_one.txt, cycles_le_100.txt,
         ../paper/numbers.tex, table_small.tex, table_cumulative.tex
"""
import subprocess, re, sys, os
import mpmath as mp
from grh_bound import constants, Lam
M = 1000; X0 = 400000000; B = 15000000000
data = '../data/'; paper = '../paper/'
def grp(n):
    s = str(n); out = ''
    while len(s) > 3: out = r'\,' + s[-3:] + out; s = s[:-3]
    return s + out
def sci(n):
    e = len(str(n))-1; m = n/10**e
    return (r'%g\cdot10^{%d}' % (m, e)) if m != 1 else (r'10^{%d}' % e)

kap = {}
for l in open(data+'tierA_kappa_le_%d.txt' % M):
    D, k = l.split(); kap[int(D)] = int(k)
nA = len(kap)
unc = [l.split() for l in open(data+'tierB_uncertified.txt')]
extra = 0
if unc:
    out = subprocess.run(['./cycles','2'], input=''.join('%s 0\n' % u[0] for u in unc), capture_output=True, text=True).stdout
    with open(data+'tierB_uncertified_exact.txt','w') as f:
        for l in out.splitlines():
            D, k = map(int, l.split()); f.write('%d %d\n' % (D,k))
            assert k > 0
            if k <= M: kap[D] = k; extra += 1
log = open(data+'run_log.txt').read()
triples = int(re.search(r'triples=(\d+)', log).group(1))
nfundA = int(re.search(r'fundamental=(\d+)', log).group(1))
nB = int(re.search(r'\(X0,B\]: (\d+)', log).group(1))
nBan = int(re.search(r'GRH pre-test\): (\d+)', log).group(1))
nBint = int(re.search(r'4A\^2 < D\): (\d+)', log).group(1))
nBunc = int(re.search(r'not certified: (\d+)', log).group(1))
maxA, maxAD = map(int, re.search(r'largest A used: (\d+) \(at D=(\d+)\)', log).groups())
assert nB == nBan + nBint + nBunc and nBunc == len(unc)

Ds = sorted(kap)
with open(data+'caliber_le_%d.txt' % M,'w') as f:
    f.write('# positive fundamental discriminants D with caliber kappa(D) <= %d :  "D kappa"\n' % M)
    for D in Ds: f.write('%d %d\n' % (D, kap[D]))
N = [0]*(M+1); Dmax = [0]*(M+1)
for D in Ds:
    k = kap[D]; N[k] += 1; Dmax[k] = max(Dmax[k], D)
with open(data+'caliber_counts.txt','w') as f:
    f.write('# m  N(m) = number of real quadratic fields of caliber m   Dmax(m) = largest discriminant of caliber m\n')
    for m in range(1, M+1): f.write('%d %d %d\n' % (m, N[m], Dmax[m]))
# principal cycle lengths -> class number one
inp = ''.join('%d %d\n' % (D, kap[D]) for D in Ds)
out = subprocess.run(['./cycles','0'], input=inp, capture_output=True, text=True).stdout
l0 = {}
for l in out.splitlines():
    D, k, l_ = map(int, l.split()); l0[D] = l_
hone = [D for D in Ds if l0[D] == kap[D]]
with open(data+'class_number_one.txt','w') as f:
    f.write('# real quadratic fields Q(sqrt d) of class number one with continued fraction period <= %d :  "D d period"\n' % M)
    for D in hone: f.write('%d %d %d\n' % (D, D if D % 4 == 1 else D//4, kap[D]))
# full cycle structure for caliber <= 100
inp = ''.join('%d %d\n' % (D, kap[D]) for D in Ds if kap[D] <= 100)
r = subprocess.run(['./cycles','1'], input=inp, capture_output=True, text=True)
assert r.returncode == 0, r.stderr
with open(data+'cycles_le_100.txt','w') as f:
    f.write('# fields of caliber <= 100 :  "D kappa h   cycle lengths"\n'); f.write(r.stdout)
cyc = [list(map(int, l.split())) for l in r.stdout.splitlines()]
assert all(c[1] == sum(c[3:]) and c[2] == len(c[3:]) for c in cyc)
assert all((c[2] == 1) == (l0[c[0]] == c[1]) for c in cyc)

# ---- analytic constants
mp.mp.dps = 40
c = constants(500, 2, dps=40)
d, k1 = c['delta'], c['kappa1']
e1 = c['A1']/(2*d*(1-k1)); e0 = (c['t0'] + c['A2']/(4*d) + c['Q'] - c['A1']*mp.log(mp.pi)/(2*d))/(1-k1)
lamM, sM = Lam(M)
F = lambda t: (mp.mpf(1)/2-e1)*t + c['Smin'] - e0 - mp.log(M*t - 2*lamM)
lo, hi = mp.mpf(10)**6, mp.mpf(10)**13
for _ in range(200):
    mid = mp.sqrt(lo*hi)
    if F(mp.log(mid)) > 0: hi = mid
    else: lo = mid
Bsign = hi; assert B > Bsign
tmono = 2*lamM/M + 1/(mp.mpf(1)/2-e1)
assert mp.log(B) > tmono and F(mp.log(B)) > 0
def trunc(x, n):  # truncate toward zero to n decimals, with dots
    s = mp.nstr(x, 30, strip_zeros=False)
    i = s.index('.'); return s[:i+1+n] + r'\ldots'
def down(x, n):   # round down to n decimals
    q = mp.floor(x*10**n)/10**n; return mp.nstr(q, 20)
def up(x, n):
    q = mp.ceil(x*10**n)/10**n; return mp.nstr(q, 20)

two = [D for D in Ds if kap[D] == 2]
dd = lambda D: D if D % 4 == 1 else D//4
macros = {
 'Mmax': str(M), 'Ntotal': grp(len(Ds)), 'Dlargest': grp(Ds[-1]), 'KapOfLargest': str(kap[Ds[-1]]),
 'Ncaltwo': str(len(two)), 'CalTwoList': ',\\ '.join(str(dd(D)) for D in sorted(two, key=dd)),
 'CalTwoFive': ',\\ '.join(str(dd(D)) for D in sorted(two, key=dd) if dd(D) % 8 == 5),
 'Nhone': grp(len(hone)), 'DlargestHone': grp(hone[-1]), 'PerLargestHone': str(kap[hone[-1]]),
 'NhoneMW': str(sum(1 for D in hone if kap[D] <= 24)),
 'Bbound': sci(B), 'Xzero': sci(X0), 'NtierB': grp(nB), 'NanalyticB': grp(nBan), 'NintegerB': grp(nBint),
 'MaxAB': grp(maxA), 'MaxADB': grp(maxAD), 'TriplesA': grp(triples), 'NlistA': grp(nA), 'NfundA': grp(nfundA),
 'LamM': down(lamM, 3), 'HalfMlogB': up(M*mp.log(B)/2, 1), 'sM': str(sM),
 'ConstSmin': trunc(c['Smin'], 10), 'ConstQ': trunc(c['Q'], 10), 'ConstAone': trunc(c['A1'], 10),
 'ConstAtwo': trunc(c['A2'], 10), 'ConstTzero': trunc(c['t0'], 10), 'ConstKone': trunc(c['kappa1'], 10),
 'ConstEone': trunc(e1, 10), 'ConstEzero': trunc(e0, 10), 'ConstCzero': trunc(c['Smin']-e0, 10),
 'ExpCzero': down(mp.exp(c['Smin']-e0), 5),
 'Tmono': up(tmono, 3), 'LogB': down(mp.log(B), 3), 'FatB': down(F(mp.log(B)), 4), 'Bsign': r'1.4531\ldots\cdot10^{10}' if M == 1000 else mp.nstr(Bsign, 6),
 'NcycleChecked': grp(len(cyc)), 'MaxHhundred': str(max(x[2] for x in cyc)), 'NhoneHundred': grp(sum(1 for x in cyc if x[2] == 1)),
 'ListOne': ',\\ '.join(str(D) for D in Ds if kap[D] == 1), 'ListTwo': ',\\ '.join(str(D) for D in Ds if kap[D] == 2),
 'ListThree': ',\\ '.join(str(D) for D in Ds if kap[D] == 3),
 'RatioLargest': '%.1f' % (Ds[-1]/M**2), 'RatioB': '%.0f' % (B/Ds[-1]),
 'NuncB': str(nBunc), 'NextraB': str(extra),
}
if nBunc == 0:
    macros['UncSentence'] = (r'In every case the first alternative occurred, that is, $\sum_{a\le A}r_D(a)>M$ for some $A$ with $4A^2<D$ '
        r'(the largest $A$ needed was $\MaxAB$, for $D=\MaxADB$), so that $\kappa(D)>M$ by \eqref{eq:lowerint}.  '
        r'No discriminant in the range was left uncertified.')
    macros['UncProofClause'] = ''
else:
    uD = sorted(int(u[0]) for u in unc)
    macros['UncSentence'] = (r'For $\NintegerB$ of them the first alternative occurred with $4A^2<D$ (the largest $A$ needed was $\MaxAB$, for $D=\MaxADB$), '
        r'so that $\kappa(D)>M$ by \eqref{eq:lowerint}.  For the remaining $%s$ discriminants, all at most $%s$, the caliber was computed exactly '
        r'by \code{cycles.c} (mode 2), again from \cref{lem:param}: %s' % (grp(nBunc), grp(uD[-1]),
        ('all of them have caliber larger than $M$ (file \\code{data/tierB\\_uncertified\\_exact.txt}).' if extra == 0 else
         '$%d$ of them have caliber at most $M$ and are included in the list (file \\code{data/tierB\\_uncertified\\_exact.txt}).' % extra)).replace('\\\\','\\'))
    macros['UncProofClause'] = ' or $D$ is one of the discriminants treated exactly there'
macros['NintegerB'] = grp(nBint)
le100 = [D for D in Ds if kap[D] <= 100]
macros['DlargestHundred'] = grp(max(le100)); macros['RatioHundred'] = '%.1f' % (max(le100)/100**2)
macros['NleHundred'] = grp(len(le100))
mn = min(range(1, M+1), key=lambda m: (N[m], m)); mx = max(range(1, M+1), key=lambda m: N[m])
assert all(N[m] > 0 for m in range(1, M+1))
macros['FewestSentence'] = (r'The smallest value of $N(m)$ is $N(%d)=%d$ and the largest is $N(%d)=%s$; on average there are %s fields of each caliber $m\le%d$.'
                            % (mn, N[mn], mx, grp(N[mx]), grp(round(len(Ds)/M)), M))
# values from test_inequality.py (re-run by README instructions); recorded here
macros.update({'NtestD': '1125', 'TestLoA': '0.841', 'TestHiA': '0.938', 'TestLoB': '0.968', 'TestHiB': '0.984'})
with open(paper+'numbers.tex','w') as f:
    for k, v in macros.items(): f.write('\\newcommand{\\%s}{%s}\n' % (k, v))
with open(paper+'table_small.tex','w') as f:
    f.write('\\begin{tabular}{rrr@{\\qquad}rrr@{\\qquad}rrr}\n\\toprule\n' + ' & '.join(['$m$ & $N(m)$ & $D_{\\max}(m)$']*3) + '\\\\\n\\midrule\n')
    for i in range(1, 11):
        f.write(' & '.join('%d & %d & %s' % (m, N[m], grp(Dmax[m])) for m in (i, i+10, i+20)) + '\\\\\n')
    f.write('\\bottomrule\n\\end{tabular}\n')
with open(paper+'table_cumulative.tex','w') as f:
    f.write('\\begin{tabular}{rrrr}\n\\toprule\n$M$ & fields with $\\kappa\\le M$ & largest $D$ & of class number one\\\\\n\\midrule\n')
    for m in (1,2,3,5,10,20,50,100,200,300,500,700,1000):
        if m > M: continue
        sel = [D for D in Ds if kap[D] <= m]
        f.write('%d & %s & %s & %s\\\\\n' % (m, grp(len(sel)), grp(max(sel)), grp(sum(1 for D in sel if l0[D] == kap[D]))))
    f.write('\\bottomrule\n\\end{tabular}\n')
print("fields with kappa <= %d: %d ; largest D = %d (kappa %d)" % (M, len(Ds), Ds[-1], kap[Ds[-1]]))
print("tier A listed %d ; tier B uncertified %d of which kappa<=M: %d" % (nA, nBunc, extra))
print("class number one with period <= %d: %d ; largest D=%d" % (M, len(hone), hone[-1]))
print("caliber 2:", [dd(D) for D in two])
print("F(log B) =", mp.nstr(F(mp.log(B)), 8), " sign change at", mp.nstr(Bsign, 10), " exp(c0) =", mp.nstr(mp.exp(c['Smin']-e0), 10))
