"""Validate a planar knot diagram and extract exact bridge-word relations.

Input JSON
==========
``{"crossings": [{"edges": [e0,e1,e2,e3], "over_pair": 0}, ...]}``

The four incident edge labels at each crossing are listed counterclockwise.
Opposite positions continue through a strand. ``over_pair == 0`` means positions
0 and 2 are the overstrand; ``over_pair == 1`` means positions 1 and 3 are.
Each edge label (an integer or string) must occur exactly twice. Crossing data
are a rotation system, not an arbitrary convention for PD tuples. In particular,
a tuple from another PD convention must be converted before use.

The empty crossing list denotes ONE crossing-free circle. For nonempty inputs,
this module verifies a connected shadow, genus zero of the given rotation
system, and exactly one knot component. It does not recognize the knot type.

Output and sign convention
==========================
``extract_bridge_data(data)`` returns a dictionary with keys:

* ``n``: crossing count;
* ``b``: number of maximal overcrossing runs in an oriented cyclic traversal;
* ``underpasses``: for each bridge i, the subsequent underpass, as a list of
  ``(over_seed, epsilon)`` pairs;
* ``lengths``: underpass lengths (positive when n > 0, summing to n);
* ``over_seed``: the bridge index containing the overvisit of each crossing;
* ``orientation_trace``: the rotated cyclic traversal, each event a dictionary
  with integer ``dart``, ``crossing``, ``position``, and Boolean ``is_over``;
* ``face_count`` and ``component_count``: validated topological counts.

Bridge i is followed by underpass i and then bridge (i+1) modulo b. An
instruction (j,e) means x_out = g_j**e x_in g_j**(-e). Epsilon is +1 exactly
when the incoming-under position is one counterclockwise step after the
incoming-over position, and -1 otherwise. This fixes one global Wirtinger
convention. Inverting every epsilon is the opposite meridian convention and
also gives an equivalent knot group (invert every generator).

For underpass instructions (j1,e1),...,(jk,ek), the conjugating word is in
REVERSE traversal order: W = g_jk**ek ... g_j1**e1. The relation is
``g_next * W = W * g_current``. Repeated seeds and Reidemeister-I loops are
permitted and must not be replaced by independent variables.

All validation and extraction operations are linear in the number of darts,
apart from Python dictionary costs and the bit lengths of supplied labels.
"""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from pathlib import Path
from typing import Any


def _cycles(permutation: list[int]) -> list[list[int]]:
    """Return cycles of an already validated permutation of range(len(p))."""
    seen = [False] * len(permutation)
    result: list[list[int]] = []
    for start in range(len(permutation)):
        if seen[start]:
            continue
        cycle: list[int] = []
        at = start
        while not seen[at]:
            seen[at] = True
            cycle.append(at)
            at = permutation[at]
        result.append(cycle)
    return result


def extract_bridge_data(data: dict[str, Any]) -> dict[str, Any]:
    """Extract an exact bridge presentation, or raise ValueError on bad input.

    This function accepts only classical planar one-component diagrams in the
    rotation-system format documented above. It never treats an invalid or
    multicomponent input as a knot and never silently repairs a PD convention.
    """
    if not isinstance(data, dict) or "crossings" not in data:
        raise ValueError("input must be an object containing a crossings list")
    crossings = data["crossings"]
    if not isinstance(crossings, list):
        raise ValueError("crossings must be a list")
    n = len(crossings)
    if n == 0:
        return {
            "n": 0,
            "b": 0,
            "underpasses": [],
            "lengths": [],
            "over_seed": [],
            "orientation_trace": [],
            "face_count": 2,
            "component_count": 1,
        }

    incidences: dict[int | str, list[int]] = defaultdict(list)
    over_pair: list[int] = []
    for crossing_index, crossing in enumerate(crossings):
        if not isinstance(crossing, dict):
            raise ValueError(f"crossing {crossing_index} must be an object")
        edges = crossing.get("edges")
        if not isinstance(edges, list) or len(edges) != 4:
            raise ValueError(f"crossing {crossing_index} must have four CCW edges")
        pair = crossing.get("over_pair")
        if type(pair) is not int or pair not in (0, 1):
            raise ValueError(f"crossing {crossing_index}: over_pair must be 0 or 1")
        over_pair.append(pair)
        for position, edge in enumerate(edges):
            if type(edge) not in (int, str):
                raise ValueError("each edge label must be an integer or string")
            incidences[edge].append(4 * crossing_index + position)

    alpha = [-1] * (4 * n)
    for edge, darts in incidences.items():
        if len(darts) != 2:
            raise ValueError(f"edge {edge!r} occurs {len(darts)} times; expected two")
        left, right = darts
        alpha[left], alpha[right] = right, left

    # Connectedness of the underlying crossing graph is needed for V-E+F=2.
    visited = {0}
    pending = [0]
    while pending:
        vertex = pending.pop()
        for position in range(4):
            neighbor = alpha[4 * vertex + position] // 4
            if neighbor not in visited:
                visited.add(neighbor)
                pending.append(neighbor)
    if len(visited) != n:
        raise ValueError("the diagram shadow is disconnected")

    def sigma(dart: int) -> int:
        return 4 * (dart // 4) + ((dart % 4 + 1) % 4)

    def opposite(dart: int) -> int:
        return 4 * (dart // 4) + ((dart % 4 + 2) % 4)

    # The input rotation system defines an orientable ribbon graph. Its face
    # cycles are sigma o alpha. Here V=n and E=2n, so genus zero iff F=n+2.
    faces = _cycles([sigma(alpha[dart]) for dart in range(4 * n)])
    face_count = len(faces)
    if face_count != n + 2:
        raise ValueError(
            "the given rotation system is not genus zero: "
            f"found {face_count} faces, expected {n + 2}"
        )

    # An incoming dart traverses the opposite halfedge, then its edge, to the
    # next incoming dart. Each unoriented knot component gives TWO cycles.
    traversal = [alpha[opposite(dart)] for dart in range(4 * n)]
    directed_cycles = _cycles(traversal)
    component_count = len(directed_cycles) // 2
    if len(directed_cycles) != 2:
        raise ValueError(
            "expected one knot component; "
            f"the diagram has {component_count} components"
        )
    trace = directed_cycles[0]  # _cycles starts its first orbit at dart zero.
    if len(trace) != 2 * n:
        raise ValueError("inconsistent one-component traversal")

    def is_over(dart: int) -> bool:
        return dart % 2 == over_pair[dart // 4]

    # Rotate to the beginning of an overrun, making underpass i follow seed i.
    start = next(
        index
        for index, dart in enumerate(trace)
        if is_over(dart) and not is_over(trace[index - 1])
    )
    trace = trace[start:] + trace[:start]
    over_seed = [-1] * n
    incoming_over = [-1] * n
    raw_underpasses: list[list[int]] = []
    at = 0
    while at < len(trace):
        seed = len(raw_underpasses)
        while at < len(trace) and is_over(trace[at]):
            dart = trace[at]
            crossing = dart // 4
            if over_seed[crossing] != -1:
                raise ValueError("crossing has repeated overvisit")
            over_seed[crossing] = seed
            incoming_over[crossing] = dart % 4
            at += 1
        underpass: list[int] = []
        while at < len(trace) and not is_over(trace[at]):
            underpass.append(trace[at])
            at += 1
        if not underpass:
            raise ValueError("empty underpass in cyclic traversal")
        raw_underpasses.append(underpass)
    if any(seed < 0 for seed in over_seed):
        raise ValueError("a crossing is missing its overvisit")

    underpasses: list[list[tuple[int, int]]] = []
    seen_under: set[int] = set()
    for underpass in raw_underpasses:
        instructions: list[tuple[int, int]] = []
        for dart in underpass:
            crossing = dart // 4
            if crossing in seen_under:
                raise ValueError("crossing has repeated under-visit")
            seen_under.add(crossing)
            epsilon = 1 if dart % 4 == (incoming_over[crossing] + 1) % 4 else -1
            instructions.append((over_seed[crossing], epsilon))
        underpasses.append(instructions)
    if len(seen_under) != n:
        raise ValueError("a crossing is missing its under-visit")

    return {
        "n": n,
        "b": len(underpasses),
        "underpasses": underpasses,
        "lengths": [len(underpass) for underpass in underpasses],
        "over_seed": over_seed,
        "orientation_trace": [
            {
                "dart": dart,
                "crossing": dart // 4,
                "position": dart % 4,
                "is_over": is_over(dart),
            }
            for dart in trace
        ],
        "face_count": face_count,
        "component_count": component_count,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("input", type=Path, help="JSON planar knot diagram")
    args = parser.parse_args()
    try:
        data = json.loads(args.input.read_text(encoding="utf-8"))
        result = extract_bridge_data(data)
    except (OSError, json.JSONDecodeError, ValueError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
