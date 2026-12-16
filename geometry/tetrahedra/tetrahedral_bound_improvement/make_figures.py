#!/usr/bin/env python3
"""Render the exact centrally symmetric hulls used in the paper.

The pictured hulls are prescribed geometric constructions, not output from
an optimizer.  The volume labels follow the proved central-hull formula.
Run from any directory; outputs are placed next to this script in figures/.
"""
from itertools import combinations, product
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np
from scipy.spatial import ConvexHull


OUT = Path(__file__).resolve().parent / "figures"
OUT.mkdir(parents=True, exist_ok=True)
P = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=float)
BLUE = "#235a95"
AMBER = "#c77c13"
GREEN = "#1b725b"
GRAY = "#52616d"


def polygon_faces(vertices):
    """Merge coplanar Qhull triangles to suppress artificial diagonals."""
    hull = ConvexHull(vertices)
    groups = {}
    for triangle, equation in zip(hull.simplices, hull.equations):
        key = tuple(np.round(equation, 9))
        groups.setdefault(key, set()).update(triangle.tolist())
    faces = []
    for equation, ids in groups.items():
        ids = sorted(ids)
        pts = vertices[ids]
        center = pts.mean(axis=0)
        normal = np.asarray(equation[:3])
        u = pts[0] - center
        u = u / np.linalg.norm(u)
        v = np.cross(normal, u)
        angles = np.arctan2((pts-center) @ v, (pts-center) @ u)
        faces.append(pts[np.argsort(angles)])
    return faces, hull.volume


def draw_box(ax, center, radii):
    vertices = np.array(list(product((-1, 1), repeat=3)), dtype=float)
    vertices = center + vertices * radii
    faces, _ = polygon_faces(vertices)
    ax.add_collection3d(Poly3DCollection(
        faces, facecolor=GREEN, alpha=0.055, edgecolor="none", zorder=1))
    signs = np.array(list(product((-1, 1), repeat=3)))
    for i, j in combinations(range(8), 2):
        if np.count_nonzero(signs[i] != signs[j]) == 1:
            ax.plot(*vertices[[i, j]].T, color=GREEN, linewidth=1.25,
                    linestyle=(0, (3, 2)), alpha=0.95, zorder=4)


def panel(ax, translation, show_box=False):
    other = translation - P
    vertices = np.vstack((P, other))
    faces, volume = polygon_faces(vertices)
    ax.add_collection3d(Poly3DCollection(
        faces, facecolor="#b6cbd9", alpha=0.11,
        edgecolor=GRAY, linewidth=0.65, zorder=1))
    # Blue edges distinguish the four vertices of the original tetrahedron.
    for i, j in combinations(range(4), 2):
        ax.plot(*P[[i, j]].T, color=BLUE, linewidth=0.85,
                alpha=0.55, zorder=2)
    if show_box:
        draw_box(ax, translation / 2, 1 - np.abs(translation) / 2)
    ax.scatter(*P.T, s=31, c=BLUE, edgecolors="white", linewidths=0.45,
               depthshade=False, zorder=5)
    ax.scatter(*other.T, s=31, c=AMBER, edgecolors="white", linewidths=0.45,
               depthshade=False, zorder=5)
    # Identical scale and viewpoint make the translation directly comparable.
    ax.set_xlim(-1.3, 1.9)
    ax.set_ylim(-1.3, 1.9)
    ax.set_zlim(-1.35, 1.85)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=20, azim=33)
    ax.set_proj_type("ortho")
    ax.set_axis_off()
    return volume


def main():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10,
        "mathtext.fontset": "dejavusans", "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })
    fig = plt.figure(figsize=(8.5, 4.6), facecolor="white")
    left = fig.add_axes((0.005, 0.19, 0.49, 0.66), projection="3d")
    right = fig.add_axes((0.505, 0.19, 0.49, 0.66), projection="3d")
    volume_left = panel(left, np.zeros(3))
    volume_right = panel(right, np.array([0.6, 0.2, 0.0]), show_box=True)
    # Numerical consistency check of these two exact, explicitly given hulls.
    assert np.isclose(volume_left, 8.0)
    assert np.isclose(volume_right, 136 / 15)

    fig.text(0.25, 0.93, "Symmetric hull at the minimum", ha="center",
             fontsize=12.5, fontweight="bold", color="#233445")
    fig.text(0.25, 0.86, r"$t=(0,0,0)\quad |H_t|/|P|=3$",
             ha="center", fontsize=12, color="#233445")
    fig.text(0.75, 0.93, "Translated hull and inner box", ha="center",
             fontsize=12.5, fontweight="bold", color="#233445")
    fig.text(0.75, 0.86,
             r"$t=(\frac{3}{5},\frac{1}{5},0)\qquad |H_t|/|P|=\frac{17}{5}$",
             ha="center", fontsize=12, color="#233445")
    fig.text(0.25, 0.22, r"$H_0=C=[-1,1]^3$", ha="center",
             fontsize=12, color="#233445")
    fig.text(0.75, 0.22,
             r"$\mathrm{center}=t/2\quad r=(\frac{7}{10},\frac{9}{10},1)$",
             ha="center", fontsize=12, color=GREEN)
    handles = [
        Line2D([], [], marker="o", color=BLUE, linestyle="-", linewidth=0.9,
               markersize=5, label=r"Original tetrahedron $P$"),
        Line2D([], [], marker="o", color=AMBER, linestyle="none",
               markersize=5, label=r"Reflected vertices $t-P$"),
        Line2D([], [], color=GREEN, linestyle=(0, (3, 2)), linewidth=1.25,
               label=r"Guaranteed inner box"),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.065),
               ncol=3, frameon=False, handlelength=1.6, columnspacing=1.3,
               fontsize=10.5)
    fig.text(0.5, 0.015,
             r"$H_t=\operatorname{conv}(P,t-P)$; both panels use the same scale and viewpoint.",
             ha="center", fontsize=10, color="#586570")
    fig.savefig(OUT / "central_hulls.pdf", bbox_inches="tight", pad_inches=0.08)
    fig.savefig(OUT / "central_hulls.png", dpi=220, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    print("Created figures/central_hulls.pdf and figures/central_hulls.png")


if __name__ == "__main__":
    main()
