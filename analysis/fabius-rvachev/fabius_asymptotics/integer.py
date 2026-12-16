"""Test the bounded-argument integer-factorial expansion using the completed product.
Independent Taylor jets use a power series for log Phi and the dyadic
product, without Gamma-zeta Fourier coefficients. See verify.py for the oracle.
"""
from verify import *
from math import comb

def jets(a,M,dps):
    # Euler's product for sinh gives a series in (a/(2 pi))^2.
    # Compute log Phi(a(1+u)), then exponentiate.
    g=[-a/2,-a/2]+[mp.zero]*(M-1)
    x=(a/(2*mp.pi))**2
    for l in range(1,dps+45):
        v=(-1)**(l-1)*mp.zeta(2*l)*x**l/(l*(4**l-1))
        for j in range(min(M,2*l)+1):g[j]+=v*comb(2*l,j)
    jet=[mp.exp(g[0])]
    for j in range(1,M+1):
        jet.append(mp.fsum(l*g[l]*jet[j-l] for l in range(1,j+1))/j)
    v=a
    while v < (dps+M+10)*mp.log(10)*2:
        h=[-mp.exp(-v)]
        for j in range(1,M+1):h.append(-h[-1]*v/j)
        h[0]+=1
        jet=[mp.fdot(h[:j+1],jet[j::-1]) for j in range(M+1)]
        v*=2
    return jet
def refs(M):
    # Cache exact reference moments independently of the Taylor jets.
    from math import comb
    while len(moments)<=M:
        n=len(moments)
        moments.append(sum(comb(n,k)*moments[k]/(n+1-k) for k in range(n))/(2**n-1))
    return [mp.mpf(v.numerator)/v.denominator for v in moments[:M+1]]
moments=[Q(1)]
def test(nlist,dps):
    mp.dps=dps
    vals=[]
    for n in nlist:
        k=n.bit_length()-1
        p=n+k
        a=mp.mpf(p)/2**k
        # Test low orders only, using the separate spectral code for late orders.
        jet=jets(a,12,dps)
        # No derivative recurrence for W here. Use the moments of the
        # falling-factorial functional on (z-1)^j by finite differences.
        corrected=[]
        for j in range(7):
            total=mp.zero
            for l in range(2*j+1):
                weights=[1]+[0]*j
                diff=0
                for h in range(l+1):
                    diff+=(-1)**(l-h)*comb(l,h)*weights[j]
                    for i in range(j,0,-1):
                        weights[i]-=h*weights[i-1]
                total+=diff*jet[l]
            corrected.append(total)
        exact=refs(n)[n]
        scale=mp.power(2,k*(k+1)//2)*factorial(n)/factorial(p)/exact
        errs=[scale*mp.fsum(corrected[i]/p**i for i in range(j))-1 for j in (1,2,3,7)]
        print(n,k,p,mp.nstr(a,9),mp.nstr(jet[0],15),*[mp.nstr(x,12) for x in errs],flush=True)
        assert abs(corrected[1]+jet[2])<mp.eps*100
        vals.extend(errs)
    return vals
if __name__=='__main__':
    from math import comb
    counts=[16,32,50,64,100,128,200,256]
    print('n k p a A(a) relative errors for J=1,2,3,7')
    lo=test(counts,62)
    hi=test(counts,92)
    change=max(abs(1-a/b) for a,b in zip(lo,hi))
    print('largest relative change',mp.nstr(change,8))
    assert change<mp.mpf('1e-25')
