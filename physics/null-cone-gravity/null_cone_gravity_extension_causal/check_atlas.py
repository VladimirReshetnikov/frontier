"""Check the shell, chart compositions, relational readout and sharp-energy clock.
Run with Python 3 and its standard library.
"""
from math import cos, pi, sin, sqrt


def close(a, b, tolerance=1e-12):
    assert abs(a - b) < tolerance, (a, b, tolerance)


def junction(m, total, radius):
    inner = sqrt(1 - 2 * m / radius)
    outer = sqrt(1 - 2 * total / radius)
    density = (inner - outer) / (4 * pi * radius)
    pressure = ((1 - total / radius) / outer -
                (1 - m / radius) / inner) / (8 * pi * radius)
    return density, pressure


def atlas(b_from, b_to, m, reading):
    proper_time, affine_distance = reading
    a_from = sqrt(1 - 2 * m / b_from)
    a_to = sqrt(1 - 2 * m / b_to)
    return (a_to * proper_time / a_from,
            (b_to - b_from + a_from * affine_distance) / a_to)


def rotate(vector, angle):
    x, y = vector
    c, s = cos(angle / 2), sin(angle / 2)
    return [c * x - s * y, s * x + c * y]


def main():
    total, radius = 1., 10.
    sigma, pressure = junction(0., total, radius)
    assert 0 < pressure < sigma
    assert junction(total, total, radius) == (0, 0)
    w, a = pressure / sigma, sqrt(1 - 2 * total / radius)
    eta = 1 / 3
    eta_min = (1-a + 2*w + 4*(1+a)*w*w) / (4*a*(1+w))
    v2 = 8*a*(1+w)*(eta-eta_min)
    # Independently differentiate the potential with an exact local linear
    # equation of state p=p0+eta*(sigma-sigma0); conservation fixes sigma(r).
    offset = (pressure - eta * sigma) / (1 + eta)
    def potential(r):
        sigma_r = (sigma + offset) * (radius/r)**(2*(1+eta)) - offset
        mass_r = 4*pi*r*r*sigma_r
        return 1 - (total/mass_r + mass_r/(2*r))**2
    h = radius * .0002
    finite_difference = (potential(radius+h) - 2*potential(radius) +
                         potential(radius-h)) / (h/radius)**2
    close(finite_difference, v2, 1e-6)
    for m in (0., .5, 1.):
        x = (2., .9)
        via_middle = atlas(5., 6., m, atlas(4., 5., m, x))
        direct = atlas(4., 6., m, x)
        for s, t in zip(via_middle, direct):
            close(s, t)
        for s, t in zip(atlas(6., 4., m, direct), x):
            close(s, t)
    # Take a pointlike readout at three Schwarzschild mass lengths.
    g = 3*pi/4
    record_B = rotate([1., 0.], g/3)
    record_F = rotate([1., 0.], g)
    gamma = sum(x*y for x, y in zip(record_B, record_F))**12
    close(gamma, 1/64)
    error = (1-sqrt(1-gamma**2))/2
    # Apply the full controlled gate with one pointer on each branch to
    # a nontrivial cat state conditioned on a four-tick cyclic clock.
    length = 4
    z = complex(.3, .4)
    y = sqrt(1 - abs(z)**2)
    prepared = [z, 0., y, 0.]
    def gate(state, direction):
        return (rotate(state[:2], direction*g/3)
                + rotate(state[2:], direction*g))
    history = [prepared] + [gate(prepared, 1)]*(length-1)
    advanced = [None]*length
    for t, state in enumerate(history):
        direction = 1 if t == 0 else -1 if t == length-1 else 0
        advanced[(t+1) % length] = gate(state, direction)
    for old, new in zip(history, advanced):
        for s, t in zip(old, new):
            close(s, t)
    print(f"Flat branch p/sigma={w:.9f}; critical dp/dsigma={eta_min:.9f}")
    print(f"R^2 V''={v2:.9f}; numerical V'' check={finite_difference:.9f}")
    print(f"Chart triple overlaps and inverse maps passed for three masses.")
    print(f"12-record visibility={gamma:.9f}; discrimination error={error:.9f}")
    print("Cyclic history is fixed under the controlled clock shift.")


if __name__ == '__main__':
    main()
