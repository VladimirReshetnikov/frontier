#!/usr/bin/env python3
"""Exact rational certificate for the combined tetrahedral bound theta=409/250.

No numerical optimization or floating-point test participates in acceptance.
All displayed decimal values are generated only after exact tests pass.
The inherited finite contact theorem is a separate, explicitly identified input.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext
import json

BETA = F(9,4)
THETA = F(409,250)
THETA0 = F(327,200)
E = F(13563,200000)       # 0.067815
D = F(197,3125)           # 0.06304; common diagonal cap
Q = E-D
U = F(4431,2000)          # original contact-coordinate cap
G = F(1,100)             # local row variance range
HD = F(459,4000)          # 0.11475, diagonal centered upper cap
HE = F(4733,10000)        # 0.4733, global centered upper cap
HG = F(1687,10000)        # 0.1687, local centered upper cap
ELL = F(6437,10000)       # global lower coordinate cap
UP = 1+HE
DEPTH0 = F(8461,4096)
R0 = F(35343,10000)
R = F(353501,100000)      # outward volume ceiling
GREF = F(211625,100000)   # outward reflected budget

checks=[]
def check(name, margin, strict=True):
    margin=F(margin)
    ok=(margin>0) if strict else (margin>=0)
    checks.append({'name':name,'strict':strict,'margin':str(margin),'decimal':str(decimal(margin)),'passed':ok})
    if not ok:
        raise AssertionError((name,str(margin),float(margin)))

def decimal(f):
    f=F(f)
    with localcontext() as ctx:
        ctx.prec=80
        return Decimal(f.numerator)/Decimal(f.denominator)

def envelope_margin(g,p):
    S=3+g; m=S/3; v=(S-p)/2
    return (1+BETA*p)*(1+BETA*v)**2-(1+BETA*m)**3*p*v*v

def variance(g,h):
    m=1+g/3
    denominator=3*((1+BETA)*(1+2*BETA)-((1+BETA*m)**3-BETA**3)*h/3)
    check('variance_denominator_'+str(g),denominator)
    return 2*(1+BETA*m)**3*(m*m+m+1)/denominator

def raw_coefficient(g,w):
    m=1+g/3
    return (BETA**3*(m*m+m+1)/3+BETA**2*w/2)/((1+BETA)**3-BETA**3)

def f(c,g):
    return 1-c*g-D*(3+g)**2/3+D**2*(3+g)-D**3

check('positive_q',Q)
check('q_less_local_range',G-Q)
check('local_less_global',E-G)
check('global_diagonal_below_one',1-D)
check('beta_d_below_three',3-BETA*D)
check('coordinate_variance_range_U_below_three',3-U)
check('coordinate_variance_range_S_below_two_U',2*U-(3+E))
check('coordinate_variance_decreases',3*U/2-(3+E))
check('elementary_contact_cap',U**2-3*THETA)
for label,g,h in [('diagonal',Q,HD),('global',E,HE),('local',G,HG)]:
    check(label+'_upper_above_mean',h-g/3)
    check(label+'_upper_below_sum',3+g-(1+h))
    check(label+'_coordinate_envelope',envelope_margin(g,1+h))
check('global_lower_positive',ELL)
check('global_lower_below_mean',1+E/3-ELL)
check('global_lower_coordinate_envelope',envelope_margin(E,ELL))
check('shifted_coordinates_positive',ELL-D)
WD=variance(Q,HD)
WE=variance(E,HE)
WG=variance(G,HG)
VE=U**2+(3+E-U)**2-(3+E)**2/3
check('endpoint_variance_positive',VE)
check('endpoint_ratio_decreases',1-Q*(F(4,3)+2*U/VE))
TD=(3+E)*D*(1+BETA*(1+Q/3))/(3-BETA*D)
check('weighted_diagonal_gap',TD**2-VE*WD*Q)
CE0=raw_coefficient(E,WE)
CG0=raw_coefficient(G,WG)
CE=CE0-D*WE/2
CG=CG0-D*WG/2
check('variance_coefficient_nonnegative',BETA**2/((1+BETA*(1+E/3))**3-BETA**3)-D)
check('global_shift_coefficient_positive',CE)
check('local_shift_coefficient_positive',CG)
check('global_dominates_local_coefficient',CE-CG)
A=f(CG,Q)
b=max((A-f(CE,G))/(G-Q),(A-f(CE,E))/D)
check('row_slope_positive',b)
check('local_left_chord',f(CG,G)-(A-b*(G-Q)),False)
check('global_left_chord',f(CE,G)-(A-b*(G-Q)),False)
check('global_right_chord',f(CE,E)-(A-b*D),False)
PMIN=1-CE0*E
check('unshifted_product_lower_positive',PMIN)
check('two_gap_decreases',PMIN-D*UP**2)
c=PMIN/UP-D*(3+E-UP)+D**2
check('two_gap_positive',c)
B=A-b*D
check('all_row_lower_bounds_positive',B)
for k in range(1,5):
    value=(A+((k-1)*c-b)*D)**k*(A+k*c*D)**(4-k)
    check('cube_vertex_type_'+str(k),value-A**4)
check('depth_authorization',2*A-THETA)

# The reflected-hull transfer to the inherited finite base.
KAPPA=DEPTH0/(2+E)
check('strict_depth_contraction',1-KAPPA)
check('pair_transfer',THETA0-(F(2,3)+KAPPA*(THETA-F(2,3))))
check('row_transfer',THETA0-THETA*(1+2*KAPPA)/3)
check('volume_ceiling',R**3-27*THETA,False)
check('reflected_budget_ceiling',((GREF+3)/4)**2-THETA,False)
check('reflected_budget_smaller_than_volume_ceiling',R-GREF)
check('corner_transfer',27*THETA0-(KAPPA*R+(1-KAPPA)*GREF)**3,False)
check('defect_transfer',(R0-1-DEPTH0)-(KAPPA**2*(R-1)+DEPTH0*(1-2*KAPPA)),False)

params={k:str(v) for k,v in [('beta',BETA),('theta',THETA),('theta0',THETA0),('e',E),('d',D),('q',Q),('U',U),('G',G),('H_diagonal',HD),('H_global',HE),('H_local',HG),('ell',ELL),('u',UP),('D0',DEPTH0),('R0',R0),('R',R),('G_reflected',GREF)]}
values={k:{'rational':str(v),'decimal':str(decimal(v))} for k,v in [('W_diagonal',WD),('W_global',WE),('W_local',WG),('C_global_raw',CE0),('C_local_raw',CG0),('C_global',CE),('C_local',CG),('A',A),('b',b),('c',c),('B',B),('kappa',KAPPA),('depth_ceiling',2*A)]}
with localcontext() as ctx:
    ctx.prec=60
    n=decimal(729/THETA)
    upper=n**(Decimal(1)/Decimal(3))
    old=decimal(729/F(81753,50000))**(Decimal(1)/Decimal(3))
    presentation={'upper':str(upper),'old_best_upper':str(old),'upper_decrease':str(old-upper),'new_interval_width':str(upper-Decimal('4.5'))}
result={'status':'PASS','parameters':params,'derived':values,'checks':checks,'presentation_only':presentation}
if __name__=='__main__':
    print(json.dumps(result,indent=2))
