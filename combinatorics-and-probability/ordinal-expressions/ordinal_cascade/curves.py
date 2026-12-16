"""Generate the coordinate lists used in the illustrative slope diagram.
The TeX file contains these coordinates already. Run with python3 curves.py.
"""
from certify import I, F, D, exact, one, phi_and_power, advance

def curve(t):
    theta=exact(t)
    k=27
    ph,u=phi_and_power(k)
    x=one.div(2**k)
    gap=I(-D,D)*u*u
    g=theta*u+gap
    p=(ph*(theta*u+gap.scale(2))).scale(2**k)
    points=['(0,0)']
    for j in range(-k,4):
        step=exact(F(2)**j/40)
        for i in range(1,41):
            x,g,p=advance(x,g,p,step,20)
            if (j>=-6 and i%10==0) or (j>=0 and i%4==0):
                assert p.hi-p.lo<D//10**7
                points.append('(%.8g,%.6f)'%(x.lo/D,(p.lo+p.hi)/(2*D)))
            if x.lo==12*D: return ' '.join(points)
    raise AssertionError

if __name__=='__main__':
    assert __debug__
    for val in ['0.45','0.51186587698','0.527']:
        print(curve(val))
