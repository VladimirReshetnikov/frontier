#!/usr/bin/env python3
"""Finite-stage illustration of the Universal Bullseye construction.

This is not a finite approximation to the transfinite coloring in any metric
sense.  It demonstrates the geometric engine used at each stage: along a
carefully chosen line of candidate translations, old-radius equations remove
at most two parameters and equal-radius collisions remove at most one.

The script repeatedly realizes one five-point black/white pattern inside the
same open disk of translation vectors.  Every witness uses radii disjoint from
all earlier witnesses, exactly as in the proof's selected witness family.
"""

from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterable, Sequence

import matplotlib.pyplot as plt
import numpy as np

OUT_DIR = Path(__file__).resolve().parent
TOL = 1.0e-8


@dataclass(frozen=True)
class Witness:
    stage: int
    translation: list[float]
    direction: list[float]
    line_parameter: float
    radii: list[float]
    colors: list[int]
    minimum_radius_separation: float
    distance_to_region_center: float


def norm2(v: np.ndarray) -> float:
    return float(np.dot(v, v))


def choose_generic_direction(points: np.ndarray, stage: int) -> np.ndarray:
    """Choose a unit direction not perpendicular to any point difference."""
    # Deterministic irrational-looking angles; the explicit check is decisive.
    golden_angle = math.pi * (3.0 - math.sqrt(5.0))
    for k in range(1, 5000):
        theta = (stage + k) * golden_angle
        v = np.array([math.cos(theta), math.sin(theta)], dtype=float)
        okay = True
        for i in range(len(points)):
            for j in range(i):
                if abs(float(np.dot(v, points[i] - points[j]))) < 1.0e-7:
                    okay = False
                    break
            if not okay:
                break
        if okay:
            return v
    raise RuntimeError("failed to find a generic direction")


def quadratic_roots(a: float, b: float, c: float) -> list[float]:
    disc = b * b - 4.0 * a * c
    if disc < -TOL:
        return []
    disc = max(0.0, disc)
    root = math.sqrt(disc)
    return [(-b - root) / (2.0 * a), (-b + root) / (2.0 * a)]


def forbidden_parameters(
    points: np.ndarray,
    line_center: np.ndarray,
    direction: np.ndarray,
    old_radii: Sequence[float],
    used_translations: Sequence[np.ndarray],
    half_length: float,
) -> list[float]:
    bad: list[float] = []

    # A new radius collides with an old radius: a quadratic equation in s.
    for point in points:
        q = point + line_center
        for radius in old_radii:
            for s in quadratic_roots(1.0, 2.0 * float(np.dot(q, direction)), norm2(q) - radius * radius):
                if -half_length <= s <= half_length:
                    bad.append(s)

    # Two new radii are equal: a linear equation in s.
    for i in range(len(points)):
        for j in range(i):
            diff = points[i] - points[j]
            denominator = 2.0 * float(np.dot(direction, diff))
            if abs(denominator) < TOL:
                raise RuntimeError("direction was not generic")
            numerator = norm2(points[j]) - norm2(points[i]) - 2.0 * float(np.dot(line_center, diff))
            s = numerator / denominator
            if -half_length <= s <= half_length:
                bad.append(s)

    # Avoid reusing a translation if an old one lies on this candidate line.
    for old_t in used_translations:
        offset = old_t - line_center
        s = float(np.dot(offset, direction))
        residual = offset - s * direction
        if np.linalg.norm(residual) < 1.0e-7 and -half_length <= s <= half_length:
            bad.append(s)

    return bad


def choose_parameter(bad: Iterable[float], half_length: float, stage: int) -> float:
    bad_values = list(bad)
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    for k in range(1, 200_000):
        u = ((k + 37 * stage) * phi) % 1.0
        s = (2.0 * u - 1.0) * half_length
        if all(abs(s - b) > 1.0e-6 for b in bad_values):
            return s
    raise RuntimeError("failed to find an admissible line parameter")


def minimum_separation(values: Sequence[float]) -> float:
    if len(values) < 2:
        return math.inf
    ordered = sorted(values)
    return min(ordered[i + 1] - ordered[i] for i in range(len(ordered) - 1))


def construct_witnesses() -> tuple[np.ndarray, list[int], np.ndarray, float, list[Witness]]:
    points = np.array(
        [
            [-0.72, -0.34],
            [0.24, -0.58],
            [0.88, 0.08],
            [0.31, 0.87],
            [-0.57, 0.67],
        ],
        dtype=float,
    )
    colors = [0, 1, 0, 1, 0]
    region_center = np.array([2.75, 1.55], dtype=float)
    region_radius = 0.95
    line_half_length = 0.82 * region_radius

    old_radii: list[float] = []
    used_translations: list[np.ndarray] = []
    witnesses: list[Witness] = []

    for stage in range(8):
        direction = choose_generic_direction(points, stage)
        bad = forbidden_parameters(
            points,
            region_center,
            direction,
            old_radii,
            used_translations,
            line_half_length,
        )
        s = choose_parameter(bad, line_half_length, stage)
        translation = region_center + s * direction
        radii = [float(np.linalg.norm(point + translation)) for point in points]

        # Independent executable checks of the stage invariants.
        if np.linalg.norm(translation - region_center) >= region_radius:
            raise AssertionError("translation escaped the prescribed open disk")
        for radius in radii:
            if any(abs(radius - old) <= 1.0e-7 for old in old_radii):
                raise AssertionError("a new radius reused an old radius")
        if minimum_separation(radii) <= 1.0e-7:
            raise AssertionError("two points acquired the same radius")

        all_after = old_radii + radii
        witnesses.append(
            Witness(
                stage=stage + 1,
                translation=translation.tolist(),
                direction=direction.tolist(),
                line_parameter=s,
                radii=radii,
                colors=colors,
                minimum_radius_separation=minimum_separation(radii),
                distance_to_region_center=float(np.linalg.norm(translation - region_center)),
            )
        )
        old_radii = all_after
        used_translations.append(translation)

    if minimum_separation(old_radii) <= 1.0e-7:
        raise AssertionError("witness spectra are not globally disjoint")

    return points, colors, region_center, region_radius, witnesses


def save_json(
    points: np.ndarray,
    colors: list[int],
    region_center: np.ndarray,
    region_radius: float,
    witnesses: list[Witness],
) -> None:
    payload = {
        "description": "Eight finite witnesses for one five-point pattern inside one open translation disk.",
        "color_convention": {"0": "black", "1": "white"},
        "pattern_points": points.tolist(),
        "pattern_colors": colors,
        "translation_region": {
            "center": region_center.tolist(),
            "radius": region_radius,
        },
        "witnesses": [asdict(w) for w in witnesses],
        "checks": {
            "all_translations_in_open_disk": True,
            "all_radii_distinct_within_each_witness": True,
            "radius_sets_pairwise_disjoint_across_witnesses": True,
        },
    }
    (OUT_DIR / "finite_demo.json").write_text(json.dumps(payload, indent=2) + "\n")


def plot_bullseye(points: np.ndarray, colors: list[int], witnesses: list[Witness]) -> None:
    fig, ax = plt.subplots(figsize=(9, 9))
    all_radii: list[tuple[float, int]] = []
    for witness in witnesses:
        all_radii.extend(zip(witness.radii, colors))

    for radius, color in sorted(all_radii):
        circle = plt.Circle(
            (0.0, 0.0),
            radius,
            fill=False,
            linewidth=0.55 if color == 1 else 0.85,
            linestyle="--" if color == 1 else "-",
            edgecolor="0.68" if color == 1 else "0.08",
            alpha=0.72,
        )
        ax.add_patch(circle)

    markers = ["o", "s", "^", "D", "v", "P", "X", "*"]
    for witness, marker in zip(witnesses, markers):
        translated = points + np.array(witness.translation)
        for xy, color in zip(translated, colors):
            ax.scatter(
                [xy[0]],
                [xy[1]],
                marker=marker,
                s=55,
                facecolors="black" if color == 0 else "white",
                edgecolors="black",
                linewidths=0.8,
                zorder=5,
            )

    max_radius = max(radius for radius, _ in all_radii) + 0.25
    ax.set_xlim(-max_radius, max_radius)
    ax.set_ylim(-max_radius, max_radius)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(
        "Finite-stage Universal Bullseye demo\n"
        "Eight copies of one pattern; every copy uses a disjoint set of radii"
    )
    ax.text(
        0.02,
        0.02,
        "solid rings / filled points = black; dashed rings / hollow points = white",
        transform=ax.transAxes,
        fontsize=9,
        verticalalignment="bottom",
    )
    fig.tight_layout()
    fig.savefig(OUT_DIR / "finite_demo_bullseye.png", dpi=180)
    plt.close(fig)


def plot_translation_region(
    region_center: np.ndarray,
    region_radius: float,
    witnesses: list[Witness],
) -> None:
    fig, ax = plt.subplots(figsize=(7, 7))
    disk = plt.Circle(region_center, region_radius, fill=False, linewidth=1.5, edgecolor="black")
    ax.add_patch(disk)
    translations = np.array([w.translation for w in witnesses])
    ax.scatter(translations[:, 0], translations[:, 1], s=60)
    for witness, xy in zip(witnesses, translations):
        ax.annotate(str(witness.stage), xy=xy, xytext=(4, 4), textcoords="offset points")
    margin = 0.18
    ax.set_xlim(region_center[0] - region_radius - margin, region_center[0] + region_radius + margin)
    ax.set_ylim(region_center[1] - region_radius - margin, region_center[1] + region_radius + margin)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("translation x-coordinate")
    ax.set_ylabel("translation y-coordinate")
    ax.set_title("All eight witness translations lie in the same prescribed open disk")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "finite_demo_translation_region.png", dpi=180)
    plt.close(fig)


def main() -> None:
    points, colors, region_center, region_radius, witnesses = construct_witnesses()
    save_json(points, colors, region_center, region_radius, witnesses)
    plot_bullseye(points, colors, witnesses)
    plot_translation_region(region_center, region_radius, witnesses)
    print("finite demo verified")
    print(f"witnesses: {len(witnesses)}")
    print(f"total assigned radii: {sum(len(w.radii) for w in witnesses)}")
    print("all witness radius sets are pairwise disjoint")


if __name__ == "__main__":
    main()
