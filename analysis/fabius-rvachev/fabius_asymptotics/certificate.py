"""Enclose the factorial-scaled F(2^(-1000000)) with integer arithmetic only.
See the last subsection of Section 10. No mpmath or network is needed.
"""
from fractions import Fraction as Q
from math import factorial, comb

n = 10**6
k = n.bit_length()-1
p = n+k
u = Q(p,2**k)
J, M, K, bits = 12, 448, 112, 280
assert 1<=u<=2 and M%2==0 and 2*(J-1)<=p
# P(v)=sum W_j(-v)/p**j. Store ordinary monomial coefficients.
P=[Q(1)]+[Q(0)]*(2*J-2)
w=[Q(1)]
for j in range(1,J):
    prev=w+[Q(0)]*2
    w=[Q(0)]+[(l*prev[l]-(prev[l-1] if l else 0))/(l+1) for l in range(2*j)]
    for i,t in enumerate(w):
        P[i]+=t/p**j
assert P[2]==-Q(1,2*p)

# Exponential approximation on [0,u].
terms=[(-u)**j/factorial(j) for j in range(K+1)]
delta=u**(K+1)/factorial(K+1)
q=Q(int(sum(terms)*2**bits),2**bits)
assert 0<sum(terms)<1 and 0<q<1
deltaq=delta+Q(1,2**bits)
# Exact moments of X, used only up to K + degree P.
mu=[Q(1)]
for j in range(1,K+len(P)):
    mu.append(sum(comb(j,l)*mu[l]/(j-l+1) for l in range(j))/(2**j-1))
tilt=[sum(t*mu[j+l] for j,t in enumerate(terms)) for l in range(len(P))]
# E[P(u(m+X)) * sum_{j<=K}(-uX)^j/j!] as a polynomial in m.
coeff=[sum(P[j]*u**j*comb(j,l)*tilt[j-l] for j in range(l,len(P)))
       for l in range(len(P))]
# Use a common denominator for integer Horner evaluation.
from math import lcm
den=lcm(*(v.denominator for v in coeff))
coeff=[int(v*den) for v in coeff]
def horner(values,x):
    ans=0
    for v in reversed(values):
        ans=ans*x+v
    return ans
# Horner in q. Each coefficient is signed using the binary digit sum.
total=Q(0)
for m in range(M-1,-1,-1):
    total=total*q+(-1)**m.bit_count()*horner(coeff,m)
estimate=total/den
poly_bound=sum(abs(a)*(u*M)**l for l,a in enumerate(P))
rounding=M*poly_bound*(M*deltaq+delta)
tail=4*J*Q(1,2**(M//2))
omitted=Q(3*(J+1)*(3*J+5),2)*Q(9*(J+1),16*p)**J
error=rounding+tail+omitted
assert 0<error<Q(1,10**58) and estimate>error

def decimal(v,d,up=False):
    a=v.numerator*10**d
    b=v.denominator
    t=(a+b-1)//b if up else a//b
    return str(t//10**d)+'.'+str(t%10**d).zfill(d)
print('n k p u',n,k,p,u)
print('Enclosure of 2^(binom(n,2)-binom(k+1,2)) p! F(2^(-n))')
print('lower',decimal(estimate-error,62))
print('upper',decimal(estimate+error,62,True))
for name,v in [('finite computation',rounding),('tail',tail),('truncation',omitted),('combined radius',error)]:
    print(name,decimal(v,80,True))
