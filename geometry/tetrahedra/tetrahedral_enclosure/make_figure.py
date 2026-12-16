#!/usr/bin/env python3
"""Reproduce the original vector illustration; requires numpy and matplotlib."""
from itertools import combinations, product
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d.art3d import Poly3DCollection


def draw(ax, tetra, cube, bounds, title):
    faces = [tetra[list(indices)] for indices in combinations(range(4), 3)]
    ax.add_collection3d(Poly3DCollection(faces, facecolors='#e6b45b',
                                       edgecolors='#8b571b', alpha=0.07, linewidths=0.8))
    for a, b in combinations(tetra, 2):
        ax.plot(*np.array([a, b]).T, color='#87571e', lw=1.25, zorder=3)
    cube_faces = []
    for axis in range(3):
        others = [j for j in range(3) if j != axis]
        for val in sorted(set(cube[:, axis])):
            pts = cube[cube[:, axis] == val]
            center = pts.mean(axis=0)
            angle = np.arctan2(pts[:, others[1]] - center[others[1]],
                               pts[:, others[0]] - center[others[0]])
            cube_faces.append(pts[np.argsort(angle)])
    ax.add_collection3d(Poly3DCollection(cube_faces, facecolors='#238ba5',
                                       edgecolors='#086780', alpha=0.23, linewidths=1.0))
    for a, b in combinations(cube, 2):
        if np.count_nonzero(a != b) == 1:
            ax.plot(*np.array([a, b]).T, color='#086780', lw=1.4, zorder=5)
    ax.set(xlim=bounds, ylim=bounds, zlim=bounds)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=19, azim=38)
    ax.set_axis_off()
    ax.set_title(title, fontsize=11, pad=0, color='#15394b')


def main():
    out = Path(__file__).parent / 'figures'
    out.mkdir(exist_ok=True)
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'pdf.fonttype': 42})
    fig = plt.figure(figsize=(9.0, 4.0), facecolor='white')
    left = fig.add_subplot(121, projection='3d')
    right = fig.add_subplot(122, projection='3d')
    cube = np.array(list(product((0.0, 1.0), repeat=3)))
    corner = np.array(((0, 0, 0), (3, 0, 0), (0, 3, 0), (0, 0, 3)))
    regular = 1.5 * np.array(((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)))
    draw(left, corner, cube, (-0.12, 3.12), 'Optimal enclosure of the unit cube\nVolume = 9/2')
    draw(right, regular, cube - 0.5, (-1.62, 1.62),
         'A regular enclosure of the same cube\nVolume = 9')
    fig.text(0.5, 0.025, 'Blue: unit cube. Gold: enclosing tetrahedron. Views use independent translations.',
             ha='center', fontsize=9, color='#38434c')
    fig.subplots_adjust(left=0, right=1, bottom=0.08, top=0.88, wspace=-0.05)
    fig.savefig(out / 'cube_enclosures.pdf', bbox_inches='tight', pad_inches=0.06)
    fig.savefig(out / 'cube_enclosures.png', dpi=180, bbox_inches='tight', pad_inches=0.06)
    print('Created figures/cube_enclosures.pdf and figures/cube_enclosures.png')


if __name__ == '__main__':
    main()
