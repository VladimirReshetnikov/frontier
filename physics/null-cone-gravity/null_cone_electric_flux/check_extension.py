#!/usr/bin/env python3
"""Numerical checks for the spherical electric sector. Python 3, standard library.

Use c=G=1, Gaussian electromagnetic normalization and Q_n=n*e.
A positive tile weight is W=int dvol_h/r^2; the Lorentzian flux amplitude
is exp[-i n^2 e^2 W/(2 hbar)]. A positively labelled shell raises n to n+k.
Checks on a prescribed metric do not integrate over gravitational fields.
"""

import cmath
import math
import random


def close(label, actual, expected, tolerance=2e-11):
    error = abs(actual - expected)
    if error > tolerance:
        raise AssertionError(f"{label}: expected {expected}, got {actual}, error {error}")
    print(f"PASS  {label}   (absolute error {error:.2e})")


def simpson(function, a, b, intervals=100):
    if intervals % 2:
        raise ValueError("Simpson quadrature needs an even number of intervals")
    step = (b - a) / intervals
    total = function(a) + function(b)
    for j in range(1, intervals):
        total += (4 if j % 2 else 2) * function(a + j * step)
    return total * step / 3


def flat_weight(u0, u1, v0, v1):
    return 2 * math.log((v1 - u1) * (v0 - u0) / ((v0 - u1) * (v1 - u0)))


def flat_checks():
    u0, u1, v0, v1 = 0.0, 1.0, 3.0, 4.0
    weight = flat_weight(u0, u1, v0, v1)
    numerical = simpson(
        lambda u: simpson(lambda v: 2 / (v - u)**2, v0, v1, 240), u0, u1, 240)
    close("flat null tile by two-dimensional quadrature", numerical, weight)
    u_cuts = [u0, 0.38, u1]
    v_cuts = [v0, 3.67, v1]
    subtiles = sum(flat_weight(a, b, c, d)
                   for a, b in zip(u_cuts, u_cuts[1:])
                   for c, d in zip(v_cuts, v_cuts[1:]))
    close("four touching null tiles have additive weight", subtiles, weight)

    # Integrate A=-Q dt/r on the four sides in positive du ^ dv orientation.
    charge = 1.7
    boundary = [(u0,v0), (u1,v0), (u1,v1), (u0,v1), (u0,v0)]
    loop = 0.0
    for (ua,va), (ub,vb) in zip(boundary, boundary[1:]):
        du, dv = ub-ua, vb-va
        loop += simpson(lambda t: -charge*(du+dv)/(va+t*dv-ua-t*du), 0, 1, 240)
    close("oriented boundary potential integral equals -Q W", loop, -charge*weight)
    print(f"      W_flat = {weight:.12f}")


def rn_weight(r_plus, r_minus, b_initial, b_final):
    displacement = b_final - b_initial
    return (2/r_plus) * (displacement
                         + r_minus*math.log1p(displacement/(b_initial-r_minus)))


def evolve_ray(r_plus, r_minus, b, duration, steps=300):
    """Classical RK4 integration in regular ingoing (v,r) coordinates."""
    def derivative(radius):
        dr_dv = (radius - r_plus)*(radius - r_minus)/(2*radius**2)
        dw_dv = (radius - r_plus)/(r_plus*radius)
        return dr_dv, dw_dv

    dt = duration / steps
    w = 0.0
    for _ in range(steps):
        r1, w1 = derivative(b)
        r2, w2 = derivative(b + dt*r1/2)
        r3, w3 = derivative(b + dt*r2/2)
        r4, w4 = derivative(b + dt*r3)
        b += dt*(r1 + 2*r2 + 2*r3 + r4)/6
        w += dt*(w1 + 2*w2 + 2*w3 + w4)/6
    return b, w


def horizon_checks():
    r_plus, b0, duration = 2.0, 2.45, 3.0
    for label, r_minus in [("subextremal", 0.5), ("extremal", 2.0)]:
        bf, w = evolve_ray(r_plus, r_minus, b0, duration)
        close(f"{label} RN null tile by advanced-time integration",
              w, rn_weight(r_plus, r_minus, b0, bf))
        print(f"      r_final = {bf:.12f}, W = {w:.12f} (advanced duration 3)")
    # Hold final radius fixed; this is an infinite-duration limiting family.
    bf = 3.0
    nonext_limit = rn_weight(r_plus, 0.5, r_plus, bf)
    near = 1e-8
    close("subextremal long-history finite limit",
          rn_weight(r_plus, 0.5, r_plus + near, bf), nonext_limit, 2e-8)
    delta1, delta2 = 1e-5, 1e-7
    ext_growth = (rn_weight(r_plus, r_plus, r_plus + delta2, bf)
                  - rn_weight(r_plus, r_plus, r_plus + delta1, bf))
    close("extremal long-history logarithm with coefficient two",
          ext_growth, 2*math.log(delta1/delta2) + 2*(delta1-delta2)/r_plus, 1e-8)


def flux_phase(n, weight, e=1.0, hbar=1.0):
    return cmath.exp(-0.5j*n*n*e*e*weight/hbar)


def quantum_checks():
    n_max = 5
    modes = range(-n_max, n_max+1)
    angles = [2*math.pi*j/37 for j in range(37)]
    largest_error = max(abs(sum(cmath.exp(1j*(n+m)*t) for t in angles)/len(angles)
                            - int(n == -m)) for n in modes for m in modes)
    close("Haar edge projection pairs opposite outward flux", largest_error, 0)

    e, hbar = 0.73, 1.37
    w1, w2 = 0.38, 1.04
    start, finish = 0.23, 2.19

    def kernel(out_angle, in_angle, weight):
        return sum(flux_phase(n, weight, e, hbar)*cmath.exp(1j*n*(out_angle-in_angle))
                   for n in modes)

    sewn = sum(kernel(finish, t, w2)*kernel(t, start, w1) for t in angles)/len(angles)
    close("finite Fourier kernels sew with normalized Haar measure",
          sewn, kernel(finish, start, w1+w2))

    rng = random.Random(619)
    max_norm_error = max_sewing_error = 0.0
    for _ in range(20):
        support = rng.sample(range(-17, 18), rng.randint(3, 24))
        a = {n: complex(rng.uniform(-1,1), rng.uniform(-1,1)) for n in support}
        norm = math.sqrt(sum(abs(z)**2 for z in a.values()))
        a = {n: z/norm for n, z in a.items()}
        composed = {n: z*flux_phase(n,w1,e,hbar)*flux_phase(n,w2,e,hbar)
                    for n,z in a.items()}
        max_norm_error = max(max_norm_error, abs(sum(abs(z)**2 for z in composed.values())-1))
        max_sewing_error = max(max_sewing_error, max(
            abs(composed[n]-a[n]*flux_phase(n,w1+w2,e,hbar)) for n in support))
    close("20 finite-support complex states preserve norm", max_norm_error, 0)
    close("20 finite-support complex states satisfy flux evolution sewing", max_sewing_error, 0)


def shell_checks():
    e, hbar = 0.73, 1.37
    n, k, w = -3, 2, 0.81
    ratio = flux_phase(n+k,w,e,hbar)/flux_phase(n,w,e,hbar)
    cross = cmath.exp(-1j*n*k*e*e*w/hbar)
    self_term = cmath.exp(-0.5j*k*k*e*e*w/hbar)
    close("charged shell ratio contains cross and self-field phases", ratio, cross*self_term)
    close("reversing charge reverses cross phase and preserves self phase",
          flux_phase(n-k,w,e,hbar)/flux_phase(n,w,e,hbar), cross.conjugate()*self_term)
    close("zero-background shell retains its self-field phase",
          flux_phase(k,w,e,hbar)/flux_phase(0,w,e,hbar), self_term)

    # Only measured shell contrasts are supplied to the reconstruction below.
    # Support -2,...,2 is known. Unequal populations at +m and -m break sign symmetry.
    probabilities = {-2: 0.07, -1: 0.12, 0: 0.19, 1: 0.33, 2: 0.29}

    def corrected_contrast(distribution, theta):
        # For k=1: theta=e^2 W/hbar. Remove the known shell self phase.
        weight = theta*hbar/(e*e)
        raw = sum(p*flux_phase(m+1,weight,e,hbar)/flux_phase(m,weight,e,hbar)
                  for m,p in distribution.items())
        return cmath.exp(0.5j*theta)*raw

    nodes = [2*math.pi*j/5 for j in range(5)]
    data = [corrected_contrast(probabilities,t) for t in nodes]
    recovered = {m: sum(z*cmath.exp(1j*m*t) for z,t in zip(data,nodes))/len(nodes)
                 for m in probabilities}
    close("five shell phases recover the five signed charge populations",
          max(abs(recovered[m]-p) for m,p in probabilities.items()), 0)
    reverse = {-m: p for m,p in probabilities.items()}
    t = math.pi/2
    original, mirrored = corrected_contrast(probabilities,t), corrected_contrast(reverse,t)
    close("opposite charge distributions conjugate the corrected contrast",
          original.conjugate(), mirrored)
    close("imaginary part resolves sign imbalance at theta=pi/2",
          original.imag, probabilities[-1]-probabilities[1])
    print(f"      Im contrast at pi/2 = {original.imag:.6f}; sign-reversed = {mirrored.imag:.6f}")


def sign_and_gravity_checks():
    e, hbar = 0.71, 1.15
    n, k = 3, -2
    w_sign = math.pi*hbar / (2*abs(n*k)*e**2)
    shift = lambda m, w: flux_phase(m+k, w, e, hbar) / flux_phase(m, w, e, hbar)
    overlap = (1 + shift(-n, w_sign).conjugate()*shift(n, w_sign)) / 2
    close("ideal opposite-sign probe states are orthogonal", abs(overlap), 0)
    w_revive = 2*math.pi*hbar / (abs(k)*e**2)
    p = {-3: 0.28, 1: 0.25, 4: 0.47}
    contrast = sum(prob*shift(m, w_revive) for m, prob in p.items())
    close("full complex fringe at the universal revival", contrast, (-1)**k)

    # Ordinary exterior of a moving dust shell. Compute M_plus using
    # the energy formula, then test the unsquared junction condition.
    grav, radius, speed = 0.8, 8.0, -0.26
    inner_mass, inner_charge, rest_mass, shell_charge = 0.9, -0.32, 0.61, 0.85
    def lapse(mass, charge):
        return 1 - 2*grav*mass/radius + grav*charge**2/radius**2
    beta_inner = math.sqrt(speed**2 + lapse(inner_mass, inner_charge))
    outer_charge = inner_charge + shell_charge
    outer_mass = (inner_mass + rest_mass*beta_inner
                  + (outer_charge**2 - inner_charge**2 - grav*rest_mass**2)/(2*radius))
    beta_outer = math.sqrt(speed**2 + lapse(outer_mass, outer_charge))
    close("charged-shell energy satisfies unsquared Israel junction",
          beta_inner - beta_outer, grav*rest_mass/radius)


if __name__ == "__main__":
    flat_checks()
    horizon_checks()
    quantum_checks()
    shell_checks()
    sign_and_gravity_checks()
    print("All checks passed.")
