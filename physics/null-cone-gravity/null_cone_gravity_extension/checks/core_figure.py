"""Regenerate core_figure.pdf and check the spherical effective metric.

Units L=1. Requires NumPy, SciPy, Matplotlib and SymPy.
"""
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

M0, R = 6., 26.
T0, T1, TMAX = 5., 23., 39.


def cutoff(t):
    if t <= T0:
        return 1.
    if t >= T1:
        return 0.
    u = (t - T0) / (T1 - T0)
    a, b = np.exp(-1/u), np.exp(-1/(1-u))
    return b / (a + b)


def trapping_radii(t):
    m = M0 * cutoff(t)**2
    c6 = 4*m*m + 1
    if 256*m**6/27 <= c6:
        return (np.nan, np.nan)
    # For y=r^2, f=0 becomes y^3-4m^2 y^2+c^6=0.
    roots = np.roots([1., -4*m*m, 0., c6])
    positive = sorted(z.real for z in roots if abs(z.imag) < 1e-8 and z.real > 0.)
    assert len(positive) == 2
    return np.sqrt(positive)


def outgoing_speed(t,r):
    b = cutoff(t)
    return 1 - np.sqrt(2*M0)*b*r / (r**6 + 4*M0*M0*b**4 + 1)**0.25


def reach_R(t,r):
    return r[0]-R


reach_R.terminal = True
reach_R.direction = 1


def make_ray(r0, rtol):
    return solve_ivp(outgoing_speed, (0., TMAX), [r0], events=reach_R,
                     dense_output=True, rtol=rtol, atol=rtol*0.01,
                     max_step=0.14, method='DOP853')


def curvature(x):
    return 3*(8-20*x+183*x**2-28*x**3+4*x**4)/(1+x)**5


def audit():
    r,c,m,x = sp.symbols("r c m x", positive=True)
    f = 1-2*m*r**2 / sp.sqrt(r**6+c**6)
    # K = f''^2 + (2 f'/r)^2 + (2(1-f)/r^2)^2 in the static chart.
    K = sp.diff(f,r,2)**2+(2*sp.diff(f,r)/r)**2+(2*(1-f)/r**2)**2
    Kdim = sp.factor(K*c**6/(4*m**2)).subs(r,c*x**sp.Rational(1,6))
    assert sp.simplify(Kdim-curvature(x))==0
    margin = 3*x*(8*x**4+36*x**3+108*x*x-103*x+60)/(1+x)**5
    assert sp.simplify(24-curvature(x)-margin)==0
    assert 103**2 < 4*108*60
    mcrit = brentq(lambda u: 256*u**6/27-(4*u*u+1.),0,2)
    tcrit = brentq(lambda t: M0*cutoff(t)**2-mcrit,T0,T1)
    print(f"Static horizons {trapping_radii(0)}; coalescence m={mcrit:.8f}, t={tcrit:.8f}")
    print("PASS: static curvature, global bound, analytic trapping discriminant.")
    return tcrit, mcrit


def main():
    tcrit, mcrit = audit()
    mpl.rcParams.update({
        'font.family':'DejaVu Sans','font.size':8.3, 'pdf.fonttype':42,
        'axes.labelsize':9,'axes.titlesize':10.3,'axes.titleweight':'bold',
        'axes.spines.top':False,'axes.spines.right':False,
        'axes.linewidth':0.65,'xtick.major.width':0.65,'ytick.major.width':0.65,
        'legend.fontsize':7.3, 'lines.solid_capstyle':'round',
    })
    fig, (left,right) = plt.subplots(1,2,figsize=(7.05,2.62),layout='constrained')
    ink, teal, grey = '#203842','#087165','#626b70'
    q = np.linspace(0.,3.1,650)
    left.plot(q,curvature(q**6),c=teal,lw=2.1,label='Regular core')
    classical = np.linspace(0.45,3.1,650)
    left.plot(classical,12/classical**6,c=grey,ls='--',lw=1.3,label='Schwarzschild')
    left.axhline(24,c=ink,ls=':',lw=1.0,label='Upper bound 24')
    left.set_yscale('log')
    left.set_ylim(0.009,58)
    left.set_xlim(0,3.1)
    left.set_title('Stationary tidal curvature',loc='left',pad=8)
    left.set_xlabel(r'Areal radius $r/c$')
    left.set_ylabel(r'Kretschmann scalar $K L_c^4$')
    left.legend(loc='lower left',frameon=False)
    left.grid(axis='y',which='major',c='#e2e4e5',lw=0.5)
    left.set_axisbelow(True)

    ts = np.linspace(0,tcrit-1e-6,450)
    hs = np.array([trapping_radii(t) for t in ts])
    ts = np.append(ts,tcrit)
    meet = np.sqrt(8/3)*mcrit
    hs = np.vstack([hs,[meet,meet]])
    right.fill_between(ts,hs[:,0],hs[:,1],color='#e1e8e7',edgecolor='none')
    right.plot(ts,hs[:,0],c=grey,ls=':',lw=1)
    right.plot(ts,hs[:,1],c=grey,ls=':',lw=1)
    for r0, ls in [(0.35,'-'),(5.,'--'),(10.7,'-.')]:
        sol = make_ray(r0,3e-11)
        tight = make_ray(r0,3e-13)
        assert sol.success and tight.success
        t = np.linspace(0.,min(sol.t[-1],tight.t[-1]),400)
        err = np.max(np.abs(sol.sol(t)[0]-tight.sol(t)[0]))
        assert err < 2e-7
        print(f"Ray r(0)={r0:.2f}, final (t,r)=({sol.t[-1]:.7f}, {sol.y[0,-1]:.7f}); tolerance-change {err:.2e}")
        right.plot(t,sol.sol(t)[0],c=ink,ls=ls,lw=1.4 if ls=='-' else 1.25)
    right.axvline(T1,c=grey,lw=0.65,ls=':')
    right.text(T1+0.5,22.2,'flat from here',fontsize=7.1,color=grey)
    right.set_xlim(0,TMAX); right.set_ylim(0,R)
    right.set_title('Future outgoing radial light rays',loc='left',pad=8)
    right.set_xlabel(r'Painlevé–Gullstrand time $t/L$')
    right.set_ylabel(r'Areal radius $r/L$')
    right.legend(handles=[Patch(facecolor='#e1e8e7',edgecolor=grey,linewidth=0.5,
                               label='Trapped spheres')],
                 loc='upper left',frameon=False)
    fig.savefig(Path(__file__).with_name('core_figure.pdf'),bbox_inches='tight',pad_inches=0.07,
                metadata={'Title':'Curvature and outgoing null rays in a spherical effective core',
                          'Creator':'Matplotlib'})
    plt.close(fig)


if __name__=='__main__':
    main()
