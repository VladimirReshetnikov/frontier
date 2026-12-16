"""Numerical check for the two explicit trees, standard Python Decimal.
The theorem does not depend on these estimates."""
from decimal import Decimal as D, localcontext

def pi_num():
    # 20+ correct digits are sufficient for choosing the integer height.
    return D('3.1415926535897932384626433832795028841971693993751')

def Q(z,n):
    x=y=D(1)
    for _ in range(n-1): x,y=y,y-z*x
    return y

def value(z,h,m,upper):
    q=Q(z,h+2)+z**(m-h-1)*Q(z,h-1)
    if upper: return q-z**(m-2)
    return q-z**(m-2)*(1-z*z)

def sine(x):
    term=y=x
    for k in range(1,50):
        term *= -x*x/((2*k)*(2*k+1))
        y+=term
    return y

def test(m,extra=0):
    with localcontext() as ctx:
        ctx.prec=55
        pi=pi_num()
        H=(2*pi*pi*m/D(2).ln())**(D(1)/3)
        h=round(H)-3
        assert h>=2 and m>=h+3
        scale=4*pi*pi/H**3*(H*D(2).ln()*D('1.5')).exp()
        start=1/(4*(1-sine(pi/(h+3))**2))
        ctx.prec=int(.61*m)+65+extra
        def root(upper):
            x=start
            # Newton with an analytic derivative of the continuant.
            for _ in range(12):
                a=b=D(1); da=db=D(0)
                saved=(a,da)
                for k in range(2,h+3):
                    a,b,da,db=b,b-x*a,db,db-a-x*da
                    if k==h-1: saved=(b,db)
                y,dy=saved
                i=m-h-1
                g=db+x**(i-1)*(i*y+x*dy)-(m-2)*x**(m-3)
                if not upper: g+=m*x**(m-1)
                x-=value(x,h,m,upper)/g
            assert abs(value(x,h,m,upper))<D(4)**(-m)*D('1e-20')
            return x
        a,b=root(False),root(True)
        assert a>b
        return h,format((a-b)/(a*b)*4**m/scale,'.10f')

if __name__=='__main__':
    print("m height explicit_gap/asymptotic_minimum")
    for m in [40,100,200,500,1000,2000,5000]:
        pair=test(m)
        assert pair==test(m,35)
        print(m,*pair,flush=True)
