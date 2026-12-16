"""Audit exact arithmetic behind the counts and the high-precision bound."""
import json
from math import factorial, comb
from fractions import Fraction
from decimal import Decimal, localcontext
from pathlib import Path

assert all(65537 % i for i in range(2,257))
assert pow(16,4,65537)==65536 and pow(16,8,65537)==1
o = json.loads(Path("census.json").read_text())
u, r = o["original"], o["refinement"]
rows = u["parts"]
assert len(rows) == 21
for c, (a,b,t,n) in rows.items():
    a,b,t,n = map(int,(a,b,t,n))
    k = factorial(5)
    for i in c:
        k //= factorial(int(i))
    assert k==t and (a*b)%t==0 and (a*b)//t==n
assert sum(int(x[3]) for x in rows.values())==int(u["badOrdered"])
cycles=(5,4,3,3,2,2,1)
multiplicity=(1,10,15,20,20,30,24)
for item, bits, failures in zip(o["coverage"],(0,1),(r["newBad"],r["higherBad"])):
    m=item["M"]
    assert int(item["ordered"])==m**5
    assert int(item["multi"])==comb(m+4,5)
    assert int(item["passOrdered"])==m**5-failures
    f = failures + sum(a * int(b) * 2**(c*bits) for a,b,c in
                       zip(multiplicity[1:],u["byCycle"][1:],cycles[1:]))
    assert f%120==0 and int(item["passMulti"])==comb(m+4,5)-f//120
t=8
lo=r["residual256"]
weights=(r["residual128"][0],lo[1]//32,lo[2]//32,sum(lo[3:])//32)
assert all(i%32==0 for i in (lo[1],lo[2],sum(lo[3:])))
assert weights==(45607890960,8949176640,2490012000,200691283212)
fail=sum(Fraction(n,2**max(t-i,0) if i<3 else 1) for i,n in enumerate(weights))/504**5
assert 1-fail>=Fraction("0.993819887")
with localcontext() as ctx:
    ctx.prec=28
    for M in o["coverage"]:
        print(M["M"],100*Decimal(M["passOrdered"])/Decimal(M["ordered"]))
    print("Precision-15 certified fraction at least",Decimal(100)*(1-Decimal(fail.numerator)/Decimal(fail.denominator)),"%")
    print("Exact rational unresolved upper bound:",fail)
