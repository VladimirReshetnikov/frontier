"""Two checks for Section 10.4. The project price schedule is not simulated."""
from fractions import Fraction as Q
from math import factorial
from verify import address, det, eye, mm, mu, vp

def word_example():
    p,D,d=3,8,4
    q=p**(d+d)
    positions=[address(d,(1,1))]*2
    power=[a+b for a in positions for b in positions]
    i=address(d,(2,2))
    assert i==112 and power==[i]*4
    c=Q(power.count(i)*p**d,p**2*factorial(2))
    def scaled(t):
        z=c*p**(t//D)
        return (z.numerator*pow(z.denominator,-1,q)%q,t%D)
    exp=(p+1)*2
    raw=scaled(exp)
    final=scaled(exp+(D-1)*d)
    twisted=scaled(exp+(D-1)*(d+1))
    assert raw==(54,0) and final==(1458,4) and twisted==(4374,3)
    assert twisted[0]%p**d==0 and twisted[0]//p**d==54
    print('Word position',i,'and value/exponent pairs',raw,final,twisted)
def rational_example():
    # One globally fixed rational matrix, two different local menus.
    B=[[Q(6),Q(1,7)],[Q(3),Q(2,7)]]
    Y=[[x] for x,y in B]
    Z=[[y] for x,y in B]
    gram=det(B)**2
    assert gram==Q(81,49)
    fees=Q(1)
    for p in [2,3,7]:
        basic=[[1,0],[0,p]]
        extra=[[0,1]]
        scores=[]
        for T in (basic,basic+extra):
            J=mm(T,B)+[[0,1]]
            score=mu(J,p)-mu(T,p)
            assert score<=vp(det(B),p)
            scores.append(score)
        assert scores[1]>=scores[0]
        print('Prime',p,'optimized bounds',scores,'actual determinant order',vp(det(B),p))
        fees*=Q(p)**vp(gram,p)
    assert fees==gram and vp(gram,7)==-2
    print('Reconstructed rational Gram determinant',gram)
if __name__=='__main__':
    word_example()
    rational_example()
