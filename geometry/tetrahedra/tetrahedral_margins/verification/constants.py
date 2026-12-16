"""Exact comparisons, with terminating decimals interpreted as rationals."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Run without -O")
q=F(1,2**32)
R=22119081575*q
r=R+174*q
assert F(103,20)<R<r<F('5.16')
assert r==F(22119081749,4294967296)
assert 27/r==F(115964116992,22119081749)
assert F(540,103)-27/r==F(94284,2278265420147)
assert (r/R)**3 < 1+F('101.4')*q
assert 73>F('101.4')*F('.71')
assert (102-F('101.4'))*F('.71')>9*7*F(1,16384)
assert R**3>5*27
assert F(3,r)**3>F(18,100)
assert (1+(172/R-F(29,3))*q)**3 < 1+73*q
assert 11*F(1,256)**2 > 102*q
assert F(1,3)*F(8,3)**2/4<F('.71')
assert F(2,1)*F(1,4)<F('.71')
assert F(7,5)**2>F(3,2)
widths=[F(1,2),F(1,2),F(1),F(1),F(2)]
for depth in range(75):
    a=max(widths)
    if depth==36: assert min(widths)==F(1,256)
    if depth==74: assert min(widths)==max(widths)==F(1,32768)
    assert min(widths)>=F(1,32768)
    if min(widths)==F(1,32768): assert a<=F(1,16384)
    widths[widths.index(a)]=a/2
assert F('.59')/4*F('.4')/F('1.6')>=F('.0365')
e=F(7,10**6)
d=F('.00664')
assert 54*e/(1-e)<F('.020')**2
assert 6*F('1.020')**2/(1-e)<F('6.28') and F('6.28')*e<d*d
assert F('1.225')**2>F(3,2)
assert 3*e+F('1.225')*d<F('.009')
assert 9*e+F('1.009')*(9*e+3*d)<F('.021')
assert F('1.633')**2>F(8,3)
assert (d*d/3+F('1.633')*d)/(1-d)<F('.01094')
assert 10*e/(1-e)<F('.000071')
assert F('5.46')-F('.000071')>F('5.4')*F('1.01094')
c=F(60,19)
assert c-3-(3*c*c/8-3)/6-F(1,36)==F(89,12996)
for k,threshold in [(F(77,2),F('5.16')),(F(200000),F('5.150001'))]:
    assert F('5.15')+F('.304')/k+F(133,40)/k**2>threshold
assert (1+F(5,308))**3<F('1.05')
assert F('5.150001')-F('5.15')*((200000+F(113,300))/(200000+F(7,5)))**3<F('.000081')
# Separation of the second enclosure from the reflected directions.
m=F('.01301')
t=F('.0132')
l=1-F('.000006')
assert (F(200000)+F(113,300))/(200000+F(7,5))>l
assert (m-F(1,320000))**2>F(3,4)*F('.015')**2
assert m/(1-m)<t and 1/(1+m)>F('.987')
assert 3*t**2+t**3<F('.00053')
assert 3-l/(1+m)*(3-F('.00053'))<F('.0391')
assert F('3.465')**2>12 and F('1.733')**2>3
assert F('3.465')*t+2*F('.00053')<F('.0469')
assert 3*F('.0391')+F('.0469')==F('.1642')
assert F('.0391')+F('1.225')*t<F('.056')
assert 3*F('.0391')+F('1.056')*F('.1642')<F('.291')
assert (F('5.46')-F('.1301'))*l/(1+F('1.733')*m)>F('5.16')
assert (F('5.46')-F('.291'))*F('.987')*F('1.987')>10
print('PASS for all scalar comparisons')
print('Improved unrestricted ratio',27/r,'=',float(27/r))
