from fractions import Fraction as F
from pathlib import Path
import json

def quantities(e,d):
    assert 0<d<=e<=F(9,100)
    ss=3+e-d
    A=1-d*ss*ss/3+d*d*ss-d**3
    B=1-d*(3+e)**2/3+d*d*(3+e)-d**3
    b=2*d+F(2,3)*d*(e-2*d)
    c=(F(7,10)-d)**2
    assert A-b*d==B
    mono=3*c*B-b*(A+3*c*d)
    assert B>F(7,10) and c>=F(61,100)**2 and 0<b<F(1,5)
    assert A+3*c*d<F(6,5) and mono>0
    return A,B,b,c,mono

# Rational hypotheses of the contact-variance gap lemma.
M=F(67,30);V0=F(1159,450);variance=F(207,82);gamma=F(3,20)
assert M*M+(3-M)**2-3==V0
assert 3*F(83,50)<M*M
assert F(73,100)*(F(307,100)-F(73,100))**2/4<1
linear=F(307,300)*gamma*F(7,100)
assert (1-linear)**2-V0*variance*gamma>0
D=F(16929,8192);oldtheta=F(163,100);oldR=F(35307,10000)
theta=F(326001,200000)
e=F(33273,500000);d=e-F(3,20)*e*e;A,B,b,c,mono=quantities(e,d)
GAP=2+e;kappa=D/GAP;h=(1-kappa)/3
rn=3530000
while F(rn,1000000)**3<27*theta:rn+=1
R=F(rn,1000000)
G=theta+2*(theta-1)/(theta+1)
M=kappa*R+(1-kappa)*G
C=kappa*kappa*(R-1)+D*(1-2*kappa)
checks={
 'gap_authorization':2*A-theta,
 'full_pair_transfer':oldtheta-(1+kappa*(theta-1)),
 'elementary_cap_transfer':2*h-(theta-oldtheta),
 'corner_budget_transfer':27*oldtheta-M**3,
 'defect_budget_transfer':oldR-(1+D)-C,
 'rational_R_ceiling':R**3-27*theta,
 'G_less_R':R-G,
}
assert all(x>0 for x in checks.values())
print('R',R,'kappa',kappa,'h',h,'G',G,'M',float(M),'C',float(C))
for name,value in checks.items(): print(name, value, float(value))
values={'theta':theta,'old_theta':oldtheta,'D':D,'old_R':oldR,'gap_e':e,'diagonal_d':d,'GAP':GAP,'kappa':kappa,'h':h,'R':R,'G':G,'M':M,'C':C,**checks}
out={k:{'exact':str(v),'decimal':float(v)} for k,v in values.items()}
(Path(__file__).resolve().parent.parent / 'verification' / 'transfer_1630005_constants.json').write_text(json.dumps(out,indent=2)+'\n')
from decimal import Decimal, getcontext
getcontext().prec=50
u=(Decimal(729*theta.denominator)/Decimal(theta.numerator))**(Decimal(1)/3)
print('new upper bound',u)
print('PASS all exact transfer comparisons; finite premise is the new theta=163/100 certificate')
