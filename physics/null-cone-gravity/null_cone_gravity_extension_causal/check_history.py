"""Reproduce the radial histories, clock checks, and two-dimensional flux figure."""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.special import expit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42})
A, B, TUBE = 0.36, 0.90, 4.0


def step(x):
    x = np.asarray(x)
    y = np.zeros_like(x, dtype=float)
    mask = (x > 0) & (x < 1)
    y[mask] = expit(1 / (1 - x[mask]) - 1 / x[mask])
    return np.where(x >= 1, 1, y)


def step_prime(x):
    if not 0 < x < 1:
        return 0.0
    value = step(x)
    return value * (1 - value) * (1 / x**2 + 1 / (1 - x)**2)


def profile(r):
    return step((r - A) / (B - A))


def mass(v):
    return step(v / 4) * (1 - step((v - 14) / 10))


def velocity(v, r):
    if r <= A:
        return 0.5
    return 0.5 - mass(v) * profile(r) / r


def velocity_gradient(v, r):
    if r <= A:
        return 0.0
    dh = step_prime((r - A) / (B - A)) / (B - A)
    return -mass(v) * (dh / r - profile(r) / r**2)


def crossing(v, y):
    return y[0] - TUBE


crossing.terminal = True
crossing.direction = 1


def trace(start):
    def rhs(v, y):
        return velocity(v, y[0]), velocity_gradient(v, y[0])
    sol = solve_ivp(rhs, (start, 45), (0, 0), rtol=2e-10, atol=2e-12,
                    max_step=0.075, events=crossing, dense_output=True)
    assert len(sol.t_events[0]) == 1
    end = sol.t_events[0][0]
    jac = 0.5 * np.exp(sol.y[1, -1]) / velocity(end, TUBE)
    return end, jac, sol


def ray_figure():
    times, radii = np.linspace(-6, 33, 480), np.linspace(0.01, TUBE, 260)
    vv, rr = np.meshgrid(times, radii)
    compactness = 2 * mass(vv) * profile(rr) / rr
    fig, ax = plt.subplots(figsize=(7.3, 3.2), layout="constrained")
    ax.contourf(vv, rr, compactness, [1, 10], colors=["#d4e5e2"])
    ax.contour(vv, rr, compactness, [1], colors=["#548c84"], linewidths=1.2)
    starts = [-6, -4.2, -2.3, 0, 4, 8, 12, 16, 19, 22]
    for start, color in zip(starts, plt.cm.cividis(np.linspace(.12, .78, len(starts)))):
        end, jac, sol = trace(start)
        sample = np.linspace(start, end, 450)
        ax.plot(sample, sol.sol(sample)[0], color=color, lw=1.45)
        ax.scatter([start], [0], color=color, s=10, zorder=5, clip_on=False)
    ax.text(5.4, 1.56, "future-trapped spheres", color="#24594f", fontsize=9)
    ax.set(xlabel="advanced time  v / M₀", ylabel="areal radius  r / M₀",
           xlim=(-6.4, 33), ylim=(0, 4.05))
    ax.axhline(TUBE, color="#79868d", ls=":", lw=.8)
    fig.savefig(OUT / "escape.pdf")
    plt.close(fig)
    for start in (-6.0, -4.2, 18.0, 22.0):
        end, jac, _ = trace(start)
        eps = 2e-4
        finite_diff = (trace(start + eps)[0] - trace(start - eps)[0]) / (2 * eps)
        assert abs(jac - finite_diff) < 0.0002 * max(1.0, jac)
        print(f"start {start:6.2f}, arrival {end:12.8f}, dv_B/ds {jac:.8g}")
    compressed = trace(8.0)[1]
    assert 0 < compressed < 1e-4
    print(f"compressed ray at s=8: dv_B/ds = {compressed:.5g}")


def smooth_ramp(u, delta):
    x = np.clip(u / delta, 0, 1)
    return x**3 * (10 - 15*x + 6*x**2)


def ramp_derivative(u, delta):
    x = np.clip(u / delta, 0, 1)
    return (30 / delta) * x**2 * (1 - x)**2


def conformal_figure():
    central, slope, delta, length = 1.0, 0.09, 2.0, 8.0
    u = np.linspace(-1, 2*length + delta + 1, 20001)
    args = (u, u-length, u-2*length)
    coeff = np.array([1, -2, 1])
    deriv = slope * sum(c*smooth_ramp(x, delta) for c, x in zip(coeff, args))
    second = slope * sum(c*ramp_derivative(x, delta) for c, x in zip(coeff, args))
    entropy = cumulative_trapezoid(deriv, u, initial=0)
    flux = (second + 6*deriv**2/central) / (2*np.pi)
    i = np.argmax(entropy)
    assert abs(entropy[-1]) < 1e-12
    assert abs(flux[i] + 15*slope/(8*np.pi*delta)) < 1e-10
    assert abs(np.trapezoid(flux * np.exp(6*entropy/central), u)) < 5e-6
    energy = np.trapezoid(flux[i:], u[i:])
    duration = 2*length + delta - u[i]
    lower_bound = 3*entropy[i]**2 / (np.pi*central*duration)
    assert energy >= lower_bound
    print(f"conformal peak S={entropy[i]:.9f}, F={flux[i]:.9f}, late energy "
          f"{energy:.9f}, lower bound {lower_bound:.9f}")
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(7.3, 3.4), sharex=True, layout="constrained")
    ax.plot(u, entropy, c="#19585b", lw=2)
    ax.set(ylabel="cut entropy  S")
    bx.axhline(0, c="#52636d", lw=.7)
    bx.plot(u, flux, c="#9e5438", lw=1.7)
    bx.fill_between(u, 0, flux, where=flux<0, color="#eecdb8")
    bx.set(xlabel="retarded time  u", ylabel="outgoing flux  F")
    for axis in (ax, bx):
        axis.axvline(u[i], c="#8a9395", lw=.7, ls="--")
    fig.savefig(OUT / "conformal.pdf")
    plt.close(fig)


def check_bridge_and_matter():
    for H, chi in [(0.1, -1), (0.2, -.3), (.28, .55), (1.1, 1), (1.0, 1)]:
        radial_extra = H*(1-chi**2)/(1-H) if abs(chi)<1 else 0.0
        radial_block = np.array([[-1+H, H*chi], [H*chi, 1+H*chi**2+radial_extra]])
        assert np.isclose(np.linalg.det(radial_block), -1)
        assert np.isclose(np.linalg.inv(radial_block)[1,1], 1-H)
        out = np.array([1, (1-H)/(1+chi*H)])
        assert abs(out @ radial_block @ out) < 1e-12
    # A finite-width pulse tends to the cap-normalized thin-pulse clock.
    rho_c, p, lam0, target, fluence = .3, .9, 1.0, 2.0, .02
    rho0 = rho_c + p*lam0
    x = 4*np.pi*fluence*rho0/p
    predicted = (target-rho0)*x/(1-x)
    width = 0.0007
    def pulse(lam, y):
        stress = fluence*np.exp(-((lam-lam0)/width)**2)/(np.sqrt(np.pi)*width)
        return y[1], -4*np.pi*stress*y[0]
    start, stop = lam0-8*width, lam0+8*width
    y = solve_ivp(pulse, (start, stop), [rho_c+p*start,p],
                  rtol=1e-11, atol=1e-13, max_step=width/10).y[:,-1]
    delay = p*(stop + (target-y[0])/y[1]) - (target-rho_c)
    assert abs(delay-predicted) < .0001
    print(f"thin-pulse normalized delay {predicted:.9f}, resolved pulse {delay:.9f}")
    for L in [1,2,3]:
        n=np.diag(np.arange(-L,L+1)); shift=np.eye(2*L+1,k=-1)
        assert np.allclose(n@shift-shift@n,shift)
    cap_fraction = .2
    k = .5
    times = np.array([.3, .6, 1.2])
    radii = np.sinh(k*times) / (k * (1-cap_fraction*np.cosh(k*times)))
    deficit = .5 * (k*times)**2
    assert np.all((1 - cap_fraction - deficit) * radii <= times)
    omega = np.array([1., 1.5, .5])
    mean_time = np.dot(omega*radii,times)/np.dot(omega,radii)
    mean_r2 = np.dot(omega,radii**2)/omega.sum()
    assert mean_r2 <= (mean_time/(1-cap_fraction-deficit.max()))**2
    assert np.all((np.exp(-deficit) - cap_fraction) * radii <= times)
    assert mean_r2 <= (mean_time/(np.exp(-deficit.max())-cap_fraction))**2
    assert 0.05 < np.log(1/.8)
    # Terminal pulse trains, with ratios evaluated before rounding their times.
    nu, eps, eta = 1.0, .2, .001
    optimum = 1 / (np.exp(-nu)-eps)
    ratios = []
    for count in [4, 16, 64, 256]:
        times_index = np.arange(count)
        y_values = np.ones(count)
        z_values = 1 - eta**(times_index+1)
        for j in range(1,count):
            weights = nu/count * (1-eta**(j-times_index[:j]))
            y_values[j] += weights @ y_values[:j]
            z_values[j] += weights @ z_values[:j]
        y_end = 1+nu/count * y_values.sum()
        z_end = 1+nu/count * z_values.sum()
        ratios.append(z_end/(1-eps*y_end))
    assert np.all(np.diff(ratios)>0) and ratios[-1]<optimum
    print("pulse-train radius ratios:", [round(x,6) for x in ratios],
          "sharp supremum:", round(optimum,6))
    critical = np.arccosh(1 / cap_fraction) / k
    near = critical - np.array([.01,.001,.0001])
    near_radii = np.sinh(k*near)/(k*(1-cap_fraction*np.cosh(k*near)))
    assert np.all(np.diff(near_radii)>0) and near_radii[-1]>100000
    w = np.exp(-np.array([4.,8.])/4)
    cap = np.vstack([np.diag(np.sqrt(w)),np.diag(np.sqrt(1-w))])
    assert np.allclose(cap.T@cap,np.eye(2))
    concurrence = 2*np.sqrt(w.prod())/w.sum()
    assert np.isclose(concurrence,1/np.cosh((8-4)/8))
    print("metric, ray, electric-link, clock-deficit and cap identities passed")


if __name__ == "__main__":
    check_bridge_and_matter()
    ray_figure()
    conformal_figure()
