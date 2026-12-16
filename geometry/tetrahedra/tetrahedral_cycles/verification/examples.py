"""Supplementary checks with rational arithmetic. No third-party packages."""
from fractions import Fraction as F

def cube_bound(x, scale=10**7):
    low, high = 0, 2*scale
    while high-low>1:
        j=(low+high)//2
        if F(j,scale)**3<=x: low=j
        else: high=j
    assert F(low,scale)**3<=x<F(high,scale)**3
    return F(low,scale)
def c(x):
    return 3*cube_bound(2-x)-3+x/2

assert 6*c(F(1,2))/5>F(82,100)
assert 2+2*F(3,8)-F(3,8)**2-F(1,16)>F(5,2)
w=F(411,1000)
j=4*(6*(w+w*w)-F(1,1000)-12*w+3*c(3*w)+c(11*w/4))
assert j>F(2526,10000)
assert j/w-w>F(1,5)
u=F(9,4)
assert u/5>w and (1+u+F(3,100))**3<(1+u)**3+1
print('Uniform example, lower J and d:',j,j/w-w)
yl=F(91082008,10**8)
yh=yl+F(1,10**8)
assert 2*yl**3+3*yl**2 < 4 < 2*yh**3+3*yh**2
xl=6*(3*yl-1-yh**3)/(4+yh**3)
xh=6*(3*yh-1-yl**3)/(4+yl**3)
assert 3+2*xh<F(549,100) and xh/3<F(3,7)
assert F(27)/(3+2*xh)>F(49406,10000)
print('Row obstruction, endpoints for x (decimals for display):',float(xl),float(xh))
assert F(27)/F(549,100)==F(300,61)<F(450,91)
R=F(81,16)
assert (3/R)**3>F(20,100) and F(27)/R<F(27,5)
assert 42777874268<F(249,100)*2**34<42777874269
print('Certified ratio bounds:',F(300,61),F(27)/R)
b=F(7,100)
t=F(3,5)
crossing=(w-b)*2/(1-w)
assert crossing==F(22,19)
assert (1+w)**3>2 and (1+crossing+b)**3-(1+crossing)**3-1==F(3585123,361000000)
k=2+4*b
r,s,t0=27*k-54,9*k**2-54,k**3
assert (r,s,t0)==(F(189,25),-F(4509,625),F(185193,15625))
assert s*s<4*r*t0 and r>0
H=max(F(1,2)+w,(F(1,2)+b)*(1+t))
assert (4*H)**3/(27*4*t)==F(877952,1171875)<F(3,4)
assert 27/(3+6*(w+(1-w)*b))==F(150000,31741)
print('Combined-test example verified')
# Table in Section 10. With M=I all entries before penalties and
# each candidate expression inside the penalty are affine in g.
# Test both endpoints and both choices of the maximum defining w.
R0=F(9,2)
D=R-3
a,b,k=F(1752,889),F(24624,112903),F(1,2)
glo,ghi=F(6299605,10**7),F(6299606,10**7)
assert glo**3 < F(1,4) < ghi**3
bounds=[(7341,7342),(-1833,-1832),(10263,10264),(7773,7774),(5282,5283)]
for g in (glo,ghi):
    v=3*(4*g-1)-3
    J=(R+R0)*v/D-3*(4*g-1)
    assert v>0 and J>0
    grad=2*a*k*g
    edge=-k+grad-1
    cost=k/2+b*g*k*k
    for (n,q),(lo,hi) in zip([(2,k-2*cost),(2,-cost),(2,0),(1,0),(0,0)],bounds):
        for factor in (2*R,R+R0):
            assert J-D*(n*grad/2+factor*q)>0
        entry=v+D*(n*edge-(2-n)*k)/2+D*D*q
        assert lo<10000*entry<hi
print('Identity shape, five matrix entries and zero penalties verified')
assert 10694468567<F(249,100)*2**32<10694468568
print('PASS')
