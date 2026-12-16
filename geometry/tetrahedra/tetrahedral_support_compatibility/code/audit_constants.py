"""Independent exact arithmetic audit for the completed theta=1621/1000 proof."""
from fractions import Fraction as F
from decimal import Decimal, getcontext
from itertools import permutations
import json, hashlib
from pathlib import Path
getcontext().prec=70
ROOT=Path(__file__).resolve().parents[1]
T=F(1621,1000);E=F(4455,65536);D=2+E;R=F(3525,1000)
A=(1-E)**3;b=2*E-F(2,3)*E**2;c=(F(7,10)-E)**2
GAP=2*(A+(3*c-b)*2*E**2/11)
poly=2-6*E+F(1797,275)*E**2-F(234,55)*E**3+F(4,3)*E**4
assert GAP==poly and GAP>T
assert 2*(1-E)**3<T
assert R**3>27*T and F(3524,1000)**3<27*T
assert E<=F(7,100) and T<=F(4107,2500)
# Cover calculation, independently using Fraction throughout.
scale=10**6
ceil=lambda x: -(-x.numerator//x.denominator)
d=T-1
s0=F(0)
for n in range(10000):
 v=F(n,10000)
 if (1+v/2)**2>=T:s0=v;break
assert s0==F(5464,10000)
s1=F(ceil((s0+d)*scale/2),scale)
def cap(t):
 vals=[]
 for n in range(1,1000):
  w=F(n,1000)
  val=(T/(1+w*t)-1)/(1-w)
  vals.append((val,n))
 val,n=min(vals)
 out=F(ceil(val*scale),scale)
 assert (1+F(n,1000)*t)*(1+(1-F(n,1000))*out)>=T
 return out,n,val
c0,w0,exact0=cap(s0);c1,w1,exact1=cap(s1)
rect=[(d,c1),(c1,d),(s1,c0),(c0,s1),(s0,s0)]
assert rect==[(F(621000,scale),F(500380,scale)),(F(500380,scale),F(621000,scale)),(F(583700,scale),F(546340,scale)),(F(546340,scale),F(583700,scale)),(F(546400,scale),F(546400,scale))]
ks=[(1,1,1,1)]
for i in range(4):
 for v in (0,1,3):
  k=[2]*4;k[i]=v;ks.append(tuple(k))
base={(k,mu) for k in ks for mu in (0,2,4,6,8,12,16)}
extra={(k,54) for k in permutations((7,11,20,20))}|{(k,11) for k in permutations((1,2,3,3))}
candidates=base|extra
assert len(ks)==13 and len(base)==91 and len(extra)==24 and len(candidates)==115
assert all(min(k)>=0 and max(k)>0 and mu>=0 for k,mu in candidates)
# Conservative max magnitude of acceptance arithmetic for these exact constants.
# Let Q=2^20, S=6Q. Rows have nonnegative coordinates and sum (1+D)S<4S.
# Each corner <=128S^3, hence |TD*C-TN*S^3| <=129621S^3.
Q=2**20;S=6*Q
assert Q%D.denominator==0
co=129621
# Base val corner portion <= 4*3Q*RD*20*co*S^3.
corner_bound=4*3*Q*1000*20*co*S**3
# Matching has at most2 edges; sums per row<=4S, pairprod<=32S².
# |db| <=84*RD*Q*S³; multiply mu<=54,TD1000.
defect_bound=54*1000*84*1000*Q*S**3
# Coeff <=RD*20*co*S³ +54*TD*RD*4S³.
coeff_bound=(1000*20*co+54*1000*1000*4)*S**3
# sum capacities <=12Q; generous overestimate for greedy correction.
greedy_bound=12*Q*coeff_bound
bound=corner_bound+defect_bound+greedy_bound
assert bound<2**127

def cube_root(x):
 x=Decimal(x.numerator)/Decimal(x.denominator);y=Decimal(2)
 for _ in range(100): y=(2*y+x/(y*y))/3
 return y
old=9/cube_root(F(81,50));new=9/cube_root(T)
out={
 'status':'PASS EXACT CONSTANTS AND IMPLEMENTATION SIZE BOUNDS',
 'threshold':str(T),'e':str(E),'D':str(D),'R':str(R),
 'gap_minus_threshold':str(GAP-T),'gap_polynomial_identity':True,
 'old_gap_at_new_depth':str(2*(1-E)**3),
 'old_gap_at_new_depth_insufficient':True,
 'gap_value_decimal':str(Decimal(GAP.numerator)/Decimal(GAP.denominator)),
 'R_cubed_minus_27theta':str(R**3-27*T),
 'cover':[[str(x),str(y)] for x,y in rect],
 'cover_weights':[f'{w0}/1000',f'{w1}/1000'],
 'cover_unrounded_caps':[str(exact0),str(exact1)],
 'candidate_count_when_edges_nonempty':len(candidates),
 'candidate_max_k':max(max(k) for k,mu in candidates),
 'candidate_max_mu':max(mu for k,mu in candidates),
 'conservative_acceptance_bound_bits':bound.bit_length(),
 'conservative_acceptance_abs_bound':str(bound),
 'old_upper_endpoint':str(old),'new_upper_endpoint':str(new),
 'endpoint_decrease':str(old-new),
 'relative_interval_width_decrease':str((old-new)/(old-Decimal('4.5'))),
 'audited_source':'code/primary_executed.cpp',
 'audited_source_sha256':hashlib.sha256((ROOT/'code/primary_executed.cpp').read_bytes()).hexdigest(),
 'execution_note':'This checks constants and bounds only; a complete finite traversal is separately required.'
}
(ROOT/'verification/constants_checked.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
