#!/usr/bin/env python3
"""Independent fixed-parameter range audit; does not execute any finite root."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import hashlib,json,argparse

def ceil(x): return -(-x.numerator//x.denominator)
def require(x,msg):
 if not x:raise ArithmeticError(msg)

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--source',type=Path,required=True)
parser.add_argument('--output',type=Path)
args=parser.parse_args()
source=args.source
require(hashlib.sha256(source.read_bytes()).hexdigest()=='5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c','Finite source differs from the independently reviewed enriched implementation')
theta=F(821,500);D=F(4235,2048);Q=2**20;S=6*Q;FD=10**6
R=F(35393,10000);Rhat=F(ceil(Q*R),Q);C=F(ceil(FD*(R-1-D)),FD)
require((R-F(1,10000))**3<27*theta<R**3,'Incorrect volume ceiling')
require(Rhat==F(1855613,524288),'Incorrect support ceiling')
require(C==F(471429,10**6),'Incorrect defect ceiling')
require(C-(R-1-D)==F(3,32000000),'Incorrect defect rounding gap')
# Direct continuous-cover tests, independent of the implementation's scan.
s=F(5629,10000);m=F(12049,20000);M=F(321,500)
inner=F(281361,500000);outer=F(514089,1000000)
cover={
 'axis':M-(theta-1),
 'central_square':(1+s/2)**2-theta,
 'inner_band':(1+s/2)*(1+inner/2)-theta,
 'outer_band':(1+F(643,1000)*m)*(1+F(357,1000)*outer)-theta}
require(cover['axis']==0 and min(cover[k] for k in cover if k!='axis')>=0,'Cover inequality fails')
require(0<outer<inner<s<m<M,'Five-rectangle ordering')
require(F(0)<D<F(21,10) and 1+D<F(31,10) and Rhat<4 and C<1,'Range hypotheses')
# Every possible Cramer denominator comes from one row-sum normal and two
# coordinate or chamber normals. Reconstruct the complete finite normal set.
normals=set()
for i in range(3):
 for sign in [-1,1]:
  v=[0,0,0];v[i]=sign;normals.add(tuple(v))
for i in range(3):
 for j in range(3):
  if i!=j:
   v=[0,0,0];v[i]=1;v[j]=-1;normals.add(tuple(v))
def determinant(a,b):
 return a[1]*b[2]-a[2]*b[1]-a[0]*b[2]+a[2]*b[0]+a[0]*b[1]-a[1]*b[0]
dets=sorted({determinant(a,b) for a,b in combinations(normals,2)})
require(dets==[-3,-2,-1,0,1,2,3],'Unexpected row denominator')
# Independent term-by-term derivation, using only reviewed invariant constants.
y=F(31,10);depth=F(21,10);maxk=3;mu=64
corner_residual=27*2*y**3+4**3
require(corner_residual<1700,'Corner residual envelope')
corner_terms=4*depth*maxk*1700
raw_defect=2*y*y+1+4*depth*y
require(raw_defect<47,'Raw defect envelope')
weighted_defect=27*mu*47
coefficient=ceil(3*1700+27*mu*y)
allocation=ceil(3*depth*coefficient)
principal=(corner_terms+weighted_defect+allocation)*FD*Q*S**3
require(principal.denominator==1 and principal<2**126,'Main 128-bit bound')
pure_row=(2*y*y+1+4*depth*y+3*depth*y)*FD*Q*S*S
require(pure_row<67*FD*Q*S*S<2**92,'Projected pure-defect bound')
pure_interval=4*depth*depth*Q*Q*FD
require(pure_interval<2**65,'Interval pure-defect bound')
# Before validity filtering, six Cramer terms contain at most one RHS each.
rejected_cramer=6*6*y*Q
constraint_sum=3*rejected_cramer
require(constraint_sum<336*Q<2**29,'Pre-filter row geometry range')
# Simple fixed scalar expressions are independently bounded by direct values.
TN,TD,DN,DD,GN,RN,RD,CD=821,500,16940,8192,16940,35393,10000,10**6
DQ=DN*(Q//DD)
small={
 'TD_times_QplusDQ':TD*(Q+DQ),'depth_cap_inner':3*GN*(Q+DQ),
 'GN_times_CD':GN*CD,'DN_times_RD':DN*RD,'DD_times_RNminusRD':DD*(RN-RD),
 'gnum_termwise':TN*TN+3*TN*TD+2*TD*TD,
 'gden':TD*(TN+TD),'maximum_row_tuple_count':28**4,
 'depth_counter':90,'node_counter':20000000}
require(max(small.values())<2**63,'Unpromoted 64-bit bound')
aux=[]
for u,v in [(DN,GN),(DN*RD,DD*(RN-RD))]:
 numerator=3*u*u*RN*Q*CD+u*(v-u)*(2*CD+3*642000)*RD*Q+2*DQ*(v-u)*v*RD*CD
 denominator=3*u*v*RD*CD
 require(0<u<=v and numerator+denominator<2**115,'Evaluated auxiliary budget range')
 require(ceil(F(numerator,denominator))<10*Q,'Budget quotient narrows safely')
 aux.append({'u':u,'v':v,'numerator_plus_denominator':numerator+denominator})
result={
 'status':'PASS','scope':'Independent source identity, continuous-cover constants, fixed native arithmetic; no complete finite traversal claimed.',
 'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
 'theta':str(theta),'D':str(D),'R':str(R),'Rhat':str(Rhat),'tau':str(Rhat**3/27),'C':str(C),
 'cover_margins':{k:str(v) for k,v in cover.items()},'row_normal_determinants':dets,
 'corner_residual_coefficient':str(corner_residual),'raw_defect_coefficient':str(raw_defect),
 'corner_terms':str(corner_terms),'weighted_defect':weighted_defect,'depth_coefficient':coefficient,
 'allocation_coefficient':allocation,'principal_abs_bound':str(principal),'principal_bound_bits':int(principal).bit_length(),
 'pure_row_exact_bound':str(pure_row),'pure_interval_exact_bound':str(pure_interval),
 'pre_filter_coordinate_bound':str(rejected_cramer),'pre_filter_constraint_bound':str(constraint_sum),
 'signed64':small,'auxiliary_budgets':aux}
print(json.dumps(result,indent=2))
if args.output:args.output.write_text(json.dumps(result,indent=2)+'\n')
