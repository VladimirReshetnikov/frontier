#!/usr/bin/env python3
"""Exact arithmetic audit of the frozen primary 327/200 certificate.
This checks source identity and scalar bounds; completion requires all 125 cases.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib,json,argparse
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
parser=argparse.ArgumentParser()
parser.add_argument('--source',type=Path,default=HERE/'verify_contacts.cpp')
parser.add_argument('--output',type=Path,default=ROOT/'verification/arithmetic_checked.json')
args=parser.parse_args()
expected='2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b'
actual=hashlib.sha256(args.source.read_bytes()).hexdigest()
assert actual==expected,'Frozen primary source mismatch'
Q=1<<20;S=6*Q;CD=FD=1_000_000;RD=10_000
signed128=(1<<127)-1;signed64=(1<<63)-1
def ceilfrac(n,d):
 assert d>0
 return -(-n//d)

def bits(n):return abs(n).bit_length()

def audit(TN,TD,DN,DD):
 GN=DN;assert Q%DD==0
 D=F(DN,DD);DQ=DN*(Q//DD)
 RN=30000
 while TD*RN**3<27*TN*RD**3:RN+=1
 gnum=TN**2+3*TN*TD-2*TD**2;gden=TD*(TN+TD)
 cnterm1=DN**2*(RN-RD)*DD
 cnterm2=DN*(GN-2*DN)*GN*RD
 cnnum=(cnterm1+cnterm2)*FD;cnden=GN**2*RD*DD
 CN=ceilfrac(cnnum,cnden)
 capmax=ceilfrac((TN-TD)*CD,TD);B=3*capmax
 Rhat=ceilfrac(RN*Q,RD)
 assert D<F(21,10) and F(CN,FD)<1 and F(Rhat,Q)<4
 # In the frozen source GN=DN, so the uniform budget equals Rhat,
 # and the first endpoint equals Rhat. The min(max()) returns Rhat.
 ep=[]
 for u,v in [(DN,GN),(DN*RD,DD*(RN-RD))]:
  terms=[3*u*u*RN*Q*CD,u*(v-u)*(2*CD+B)*RD*Q,2*DQ*(v-u)*v*RD*CD]
  assert v>=u and all(z>=0 for z in terms)
  num=sum(terms);den=3*u*v*RD*CD
  assert num+den-1<signed128
  val=ceilfrac(num,den);assert val<signed64
  ep.append({'u':u,'v':v,'terms':terms,'numerator_upper':num,'denominator':den,'directed_division_absolute_upper':num+den,'bits':bits(num+den),'quotient_upper':val})
 # Bound cover initialization and every sampled q in optcap(). It is safe
 # to use every integral b from 0 to capmax in the affine b expressions;
 # maxima of each absolute term are attained at those two endpoints.
 cover_bounds=[]
 for q in range(1,1000):
  for b in [0,capmax]:
   num=1000*(TN*1000*CD-TD*(1000*CD+q*b))
   den=TD*(1000-q)*(1000*CD+q*b)
   cover_bounds.append(abs(num*CD)+den)
 max_cover=max(cover_bounds)
 assert max_cover<signed128
 # 3*GN*(Q+lo) is evaluated in int64 before being added; the last
 # term is zero in both audited parameter sets.
 inner_max=3*GN*(Q+DQ)+6*abs(GN-DN)*Q
 assert inner_max<signed64
 depth_poly_bound=max(TD*(Q+DQ)*inner_max,9*TN*GN*Q*Q)
 assert depth_poly_bound<signed128
 # Principal partial sums, with old coefficient maxima k<=3,mu<=16.
 principal=105000*FD*Q*S**3
 assert principal<1<<125
 pure_defect_rows=67*FD*Q*S**2
 # All row vertex Cramer determinants: B<=3.1Q, normals<=1.
 # Integer ceiling versions of the old broad bounds.
 det_bound=ceilfrac(186*Q,10)
 candidate_coordinate_bound=6*det_bound
 row_membership_bound=3*candidate_coordinate_bound
 assert row_membership_bound<1<<29
 # Initialization defect quotient may involve cancellation; absolute
 # term sum, then the directed-division adjustment, is used here.
 cn_abs_bound=(abs(cnterm1)+abs(cnterm2))*FD+cnden
 assert cn_abs_bound<signed128
 uniform_num=DN*RN*gden*Q
 uniform_den=GN*RD*gden
 assert uniform_num+uniform_den<signed128
 # Explicit list of remaining 64-bit-only prefixes / parameter products.
 small={
  'GN_CD':GN*CD,'TD_Q_plus_DQ':TD*(Q+DQ),
  'DN_RD':DN*RD,'DD_RN_minus_RD':DD*(RN-RD),
  'depth_inner':inner_max,'gnum':gnum,'gden':gden,
  'max_FD_k':FD*3,'max_mu27FD':16*27*FD,
  'max_six_budget':6*Rhat,
  'max_coordinate_right_hand_side':ceilfrac(31*Q,10),
  'max_contract_temporary_absolute':9*DQ,
  'max_contract_temporary_sum':30*DQ,
  'max_candidate_rows_product':28**4,
 }
 assert max(small.values())<signed64
 return {
  'parameters':{'TN':TN,'TD':TD,'DN':DN,'DD':DD,'GN':GN,'D':str(D),'Q':Q,'S':S,'DQ':DQ,'RN':RN,'RD':RD,'CN':CN,'FD':FD,'gnum':gnum,'gden':gden,'capmax':capmax,'cap_sum_max':B,'Rhat_numerator_Q':Rhat},
  'endpoint_budget_bounds':ep,
  'principal_bound':principal,'principal_bits':bits(principal),'principal_below_2_125':principal<1<<125,
  'pure_defect_rows_bound':pure_defect_rows,'pure_defect_rows_bits':bits(pure_defect_rows),
  'row_Cramer_bound':det_bound,'candidate_coordinate_bound':candidate_coordinate_bound,'row_membership_bound':row_membership_bound,
  'defect_initialization_absolute_bound':cn_abs_bound,'defect_initialization_bits':bits(cn_abs_bound),
  'cover_directed_division_absolute_bound':max_cover,'cover_bits':bits(max_cover),
  'depth_polynomial_absolute_bound':depth_poly_bound,'depth_polynomial_bits':bits(depth_poly_bound),
  'uniform_budget_directed_division_bound':uniform_num+uniform_den,'uniform_budget_bits':bits(uniform_num+uniform_den),
  'safe_64_bit_prefixes':small,
  'all_audited_ranges_safe':True,
 }
result=audit(327,200,16922,8192)
e=F(16922,8192)-2
gap=2-6*e+F(36,5)*e**2-F(608,125)*e**3+F(1208,625)*e**4-F(2,5)*e**5+F(4,125)*e**6
theta=F(327,200)
assert F(321,5000)<=e<=F(7,100) and theta<=F(4107,2500)
assert gap>theta
R=F(result['parameters']['RN'],RD)
assert R**3>27*theta
root=0
while 200*(20000+root)**2<327*400000000:root+=1
central=100*root;largest=635000
rect=[];weights=[]
for j in range(2):
 lo=central+(largest-central)*j//2
 hi=central+ceilfrac((largest-central)*(j+1),2)
 opts=[]
 for w in range(1,1000):
  cap=(theta/(1+F(w,1000)*F(lo,CD))-1)/(1-F(w,1000))
  opts.append((ceilfrac(cap.numerator*CD,cap.denominator),w,cap))
 val,w,cap=min(opts)
 rect.append((hi,val));weights.append({'larger_lower':str(F(lo,CD)),'larger_upper':str(F(hi,CD)),'weight':str(F(w,1000)),'raw_cap':str(cap),'outward_cap':str(F(val,CD))})
assert central==557400
assert rect==[(596200,557285),(635000,509546)]
caps=[rect[1],rect[1][::-1],rect[0],rect[0][::-1],(central,central)]
result.update({
 'source_sha256':actual,'source_unchanged_from_attachment':True,
 'scope':'Arithmetic and source audit only; full primary forest coverage is established by separate execution records.',
 'theta':str(theta),'retained_gap_e':str(e),'analytic_gap':str(gap),'analytic_gap_margin':str(gap-theta),
 'gap_parameter_range_verified':True,'volume_cube_margin':str(R**3-27*theta),
 'cover_denominator':CD,'cover':caps,'cover_weight_checks':weights,'root_cases':125,
 'max_k':3,'max_mu':16,'max_candidate_count':189,
 'all_checks_passed':True,
})
args.output.write_text(json.dumps(result,indent=2)+'\n')
print('PASS primary frozen source',actual)
print('PASS parameters',result['parameters'])
print('PASS exact new depth-gap margin',gap-theta)
print('PASS principal bound',result['principal_bound'],'<2^125')
print('PASS largest endpoint bits',max(x['bits']for x in result['endpoint_budget_bounds']))
print('Wrote',args.output)
