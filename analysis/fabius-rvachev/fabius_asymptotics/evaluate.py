"""Evaluate F(2**(-v)), v >= 1, with an analytic bound for the omitted terms.
The bound is evaluated numerically. Arithmetic roundoff is not included.
"""
from argparse import ArgumentParser
from math import factorial
from mpmath import mp
from integer import jets

def evaluate(v, terms=6, digits=40):
    if terms < 1 or digits < 2:
        raise ValueError("terms >= 1 and digits >= 2 are required")
    with mp.workdps(digits+30+2*terms+2*len(str(v))):
        v=mp.mpf(v)
        if not mp.isfinite(v) or v < 1:
            raise ValueError("use v >= 1")
        if v==int(v):
            p=int(v)+int(v).bit_length()-1
        else:
            p=int(mp.floor(v+mp.log(v,2)))
        u=p*mp.power(2,v-p)
        # Real Taylor series of A(u(1+h)).
        a=jets(u,2*terms,mp.dps)
        derivatives=[q*factorial(j) for j,q in enumerate(a)]
        coeffs=[a[0]]
        w=[mp.one]
        for j in range(1,terms):
            prev=w+[mp.zero,mp.zero]
            w=[mp.zero]+[(-l*prev[l]-(prev[l-1] if l else 0))/(l+1)
                         for l in range(2*j)]
            coeffs.append(mp.fdot(w,derivatives[:len(w)]))
        scaled=mp.fsum(c/p**j for j,c in enumerate(coeffs))
        prefactor=mp.power(2,p*(p+1)//2-p*v)/mp.factorial(p)
        b=terms+1
        err=mp.e*b/(-mp.expm1(-mp.log(2)*u/b))*(b/(mp.e*mp.log(2)*p))**terms
        relative=err/(abs(scaled)-err) if abs(scaled)>err else mp.inf
        return dict(p=p,u=u,scaled=scaled,value=prefactor*scaled,
                    absolute_bound=prefactor*err,relative_bound=relative)

if __name__=='__main__':
    cli=ArgumentParser(description=__doc__)
    cli.add_argument('v',help='exponent in x = 2^(-v), e.g. 128 or 1234.5')
    cli.add_argument('-J','--terms',type=int,default=6,help='number of terms including the leading term')
    cli.add_argument('--digits',type=int,default=40,help='display precision, not a guaranteed accuracy')
    args=cli.parse_args()
    result=evaluate(args.v,args.terms,args.digits)
    for key,value in result.items():
        print(key,mp.nstr(value,args.digits))
    print("Bounds cover truncation only. A relative bound of +inf is inconclusive.")
