"""Numerical controls on the weight-three arc. Requires only mpmath."""
import mpmath as m

m.mp.dps = 35
L2 = lambda z: m.polylog(2, z)
L3 = lambda z: m.polylog(3, z)
R = m.findroot(lambda x: L2(1-x) + m.log(x)*m.log(x-1), (5,6))
L = m.log(R-1)
angle_limit = 2*m.pi*L/(m.pi**2-L**2)
print('Terminal radius', m.nstr(R,24))
print('Terminal slope', m.nstr(angle_limit,24))

def F(z):
    v = m.log(1-z)
    return m.zeta(3) + m.log(z)*v**2/2 + v*L2(1-z)-L3(1-z)

def angle_and_speed(rho):
    # Newton's method for Im F, using the exact angular derivative.
    theta = m.acos(rho/R) * m.sqrt(1-rho/R)
    for k in range(35):
        z = rho*m.exp(1j*theta)
        derivative = m.log(1-z)**2/2
        delta = F(z).imag/derivative.real
        if abs(delta) < m.mpf('1e-24'):
            break
        theta -= delta
    assert 0 < theta < m.pi/2 and abs(delta) < m.mpf('1e-24')
    return theta, -abs(derivative)**2/(rho*derivative.real)

nodes,weights = m.gauss_quadrature(48, 'legendre')
values = [m.mpf(0) for _ in range(5)]
last = m.mpf(1)/3
for t,w in zip(nodes,weights):
    rho = R*(1+t)/2
    theta,speed = angle_and_speed(rho)
    c = m.cos(theta)/rho
    assert 1/R < c < last
    last = c
    tests = [1,theta,rho*m.sin(theta),m.sin(theta)/rho,rho**3*m.sin(3*theta)]
    for j,v in enumerate(tests):
        values[j] += w*speed*v*R/2
targets = [
    L3(1-R)-m.zeta(3)+m.log(R)*(L**2+m.pi**2)/2,
    m.pi*(m.zeta(2)*m.log(R)-m.zeta(3)+L3(1/R)-m.log(R)**3/6),
    m.pi*(R-1)*(L-1),
    m.pi*(m.log(R)-(1-1/R)*L),
    m.pi*sum(m.binomial(2,k-1)*(R-1)**k/k*(L-1/m.mpf(k)) for k in range(1,4))
]
print('48-point Gauss-Legendre comparison')
for name,value,target in zip(['M', 'angle', 's=1', 's=-1 (negated)', 's=3'], values, targets):
    print(name, 'value', m.nstr(value,20), 'absolute residual', m.nstr(abs(value-target),5))
    assert abs(value-target) < m.mpf('1e-15')

# Optional output reproducing the coordinates in the embedded plots.
import sys
if '--coordinates' in sys.argv:
    left = [(0,0)]
    right = [(0,1/m.mpf(3))]
    for j in range(1,64):
        rho = R*j/64
        theta = angle_and_speed(rho)[0]
        left.append((rho*m.cos(theta),rho*m.sin(theta)))
        right.append((rho,m.cos(theta)/rho))
    left.append((R,0))
    right.append((R,1/R))
    for series in [left,right]:
        print(' '.join(f'({float(x):.7f},{float(y):.7f})' for x,y in series))
