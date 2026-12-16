"""Ball certificate for the geometry of the first three inverse profiles.
Requires python-flint. The omitted Fourier tails are bounded in the paper.
"""
from flint import arb, acb, ctx
from math import factorial, comb
ctx.prec=190
L=arb(2).log()
D=1/L
w=2*arb.pi()/L
I=acb(0,1)
def c(k):
    s=-I*w*k
    return -s.gamma()*(1+s).zeta()*D

class Poly:
    # Fourier polynomial and bound on omitted part in weighted l1 norm.
    def __init__(self,terms,err=0):
        self.a=terms if isinstance(terms,dict) else {0: acb(terms)}
        self.err=arb(err)
    def norm(self):
        return sum((1+abs(k))**3*abs(v) for k,v in self.a.items())
    def __add__(self,y):
        if not isinstance(y,Poly): y=Poly(y)
        a=self.a.copy()
        for k,t in y.a.items(): a[k]=a.get(k,0)+t
        return Poly(a,self.err+y.err)
    __radd__=__add__
    def __neg__(self): return Poly({k:-v for k,v in self.a.items()},self.err)
    def __sub__(self,y): return self+(-y)
    def __mul__(self,y):
        if not isinstance(y,Poly): y=Poly(y)
        a={}
        for k,t in self.a.items():
            for j,u in y.a.items(): a[k+j]=a.get(k+j,0)+t*u
        return Poly(a,self.err*(y.norm()+y.err)+y.err*self.norm())
    __rmul__=__mul__
    def harmonic(self,k):
        u=2*self.a[k]
        return u.real,-u.imag
    def tail(self,keep,power):
        return self.err+sum(abs(k)**power*abs(v) for k,v in self.a.items()
                            if k and abs(k) not in keep)

rot=c(1).conjugate()/abs(c(1))
A=2*abs(c(1))
def jet(j):
    a={}
    for k in range(1,5):
        a[k]=c(k)*rot**k*(I*w*k)**j
        a[-k]=a[k].conjugate()
    return Poly(a,arb("1e-18"))
f,f1,f2,f3,f4=map(jet,range(5))
U=f2+f*(w*w)+(f1-f)*(f1-f)
# Derivatives at z=1 of the logarithm of exp(-f(z-1))*B(z).
l=[0,f1-f+arb(1)/2,f2-f1-D-arb(1)/2,
   f3-3*f2+2*f1+3*D+1,f4-6*f3+11*f2-6*f1-11*D-3]
b=[Poly(1)]
for j in range(1,5):
    b.append(sum(comb(j-1,h-1)*l[h]*b[j-h] for h in range(1,j+1)))
V=b[1]*(b[2]*arb("0.5")+arb(1)/12)-b[3]*(arb(1)/3)-b[4]*arb("0.125")+b[2]*b[2]*arb("0.125")
def display(name,*values):
    print(name,*[v.str(9) for v in values])
display('A',A)
display('f, k>=2',f.tail([1],3))
display('U, second',*U.harmonic(2))
display('U, other',U.tail([2],3))
display('V, first',*V.harmonic(1))
display('V, k>=2',V.tail([1],3))
if not __debug__: raise RuntimeError('Enable assertions')
assert arb('2.12e-6') < A < arb('2.13e-6')
assert f.tail([1],3)<arb('1.1e-11')
B,K=U.harmonic(2)
assert abs(B)<arb('1.04e-10') and arb('2.04e-10')<K<arb('2.05e-10')
assert U.tail([2],3)<arb('4.6e-15')
C,S=V.harmonic(1)
assert abs(C)<arb('0.002') and arb('0.00029')<S<arb('0.00030')
assert V.tail([1],3)<arb('1e-7')
print('All interval comparisons passed.')
