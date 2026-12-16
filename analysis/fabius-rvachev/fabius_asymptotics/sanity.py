"""Check exact inclusion-exclusion, the two coefficient algorithms and the certificate."""
from math import comb, factorial
from fractions import Fraction as Q
from pathlib import Path
from subprocess import check_output
from sys import executable
from mpmath import mp
from verify import dyadics
from evaluate import evaluate
base=Path(__file__).resolve().parent
F=dyadics(140)
mu=[f*factorial(n)*2**(n*(n-1)//2) for n,f in enumerate(F)]
for n in range(1,36):
    k=n.bit_length()-1
    p=n+k
    direct=F[n]*factorial(p)*Q(2)**(n*(n-1)//2-k*(k+1)//2)
    shifted=sum((-1)**m.bit_count()*sum(comb(p,j)*(-1)**j*(2**k-m)**(p-j)*mu[j]
                for j in range(p+1)) for m in range(2**k))/2**(p*k)
    assert direct==shifted
print('Exact simplex identity verified at n=1,...,35.')
mp.dps=90
for n in (16,32,50,64,100,128):
    exact=mp.mpf(F[n].numerator)/F[n].denominator
    for j in (1,2,3,7,10):
        result=evaluate(str(n),j,50)
        assert abs(result['value']-exact)<=result['absolute_bound']
print('Direct evaluations satisfy the truncation bound in 30 tests.')
text=check_output([executable,str(base/'certificate.py')]).decode().splitlines()
assert text==(base/'certificate.txt').read_text().splitlines()
lo,hi=(mp.mpf(row.split()[1]) for row in text[2:4])
assert lo<evaluate('1000000',16,80)['scaled']<hi
print('The exact rational certificate reproduces. The independent product evaluation lies inside it.')
