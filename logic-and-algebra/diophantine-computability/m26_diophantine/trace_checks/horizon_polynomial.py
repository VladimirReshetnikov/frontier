#!/usr/bin/env python3
"""Construct and evaluate the time-unrolled polynomial for a fixed horizon T."""

import argparse
import json
from math import prod

from verify_events import FIRST_EIGHT, load_table, marked


def candidate(table, time):
    """Build integer assignments using a sparse tape, independently of the residual."""
    state = head = count = 0
    ones = set()
    rows = []
    divisions = []
    for t in range(time + 1):
        left = sum(1 << (head - 1 - x) for x in ones if x < head)
        right = sum(1 << (x - head) for x in ones if x >= head)
        rows.append([state, left, right, count])
        if t == time:
            break
        left_tail, left_bit = divmod(left, 2)
        right_tail, read = divmod(right, 2)
        divisions.append([left_tail, left_bit, right_tail, read])
        count += int(marked(state, read))
        write, direction, state = table[state][read]
        if write:
            ones.add(head)
        else:
            ones.discard(head)
        head += 1 if direction == "R" else -1
    return {"rows": rows, "divisions": divisions, "final_half": rows[-1][2] // 2}


def arm_factor(current, halves, following, arm_state, arm_read, instruction):
    state, left, _, count = current
    left_tail, left_bit, right_tail, read = halves
    next_state, next_left, next_right, next_count = following
    write, direction, target = instruction
    if direction == "R":
        left_out = 2 * left + write
        right_out = right_tail
    else:
        left_out = left_tail
        right_out = left_bit + 2 * write + 4 * right_tail
    increment = int(marked(arm_state, arm_read))
    return ((state - arm_state) ** 2 + (read - arm_read) ** 2
            + (next_state - target) ** 2 + (next_left - left_out) ** 2
            + (next_right - right_out) ** 2 + (next_count - count - increment) ** 2)


def residual(table, rank, time, witness):
    """Evaluate an ordinary polynomial on a well-shaped, nonnegative assignment."""
    rows = witness["rows"]
    divisions = witness["divisions"]
    final_half = witness["final_half"]
    if len(rows) != time + 1 or len(divisions) != time:
        raise ValueError("wrong number of rows for horizon")
    if any(len(row) != 4 for row in rows + divisions):
        raise ValueError("each row and division record needs four entries")
    coordinates = [x for row in rows + divisions for x in row] + [final_half]
    if any(type(x) is not int or x < 0 for x in coordinates):
        raise ValueError("all coordinates must be natural numbers")
    value = sum(x * x for x in rows[0])
    for i in range(time):
        _, left, right, _ = rows[i]
        left_tail, left_bit, right_tail, read = divisions[i]
        value += ((left - 2 * left_tail - left_bit) ** 2
                  + (right - 2 * right_tail - read) ** 2
                  + (left_bit * (left_bit - 1)) ** 2 + (read * (read - 1)) ** 2)
        value += prod(arm_factor(rows[i], divisions[i], rows[i + 1],
                                 q, b, instruction)
                      for q, arms in enumerate(table) for b, instruction in enumerate(arms))
    state, _, right, count = rows[-1]
    return value + (state - 11) ** 2 + (right - 2 * final_half) ** 2 + (count + 1 - rank) ** 2


def self_test(table):
    for rank, (time, _) in enumerate(FIRST_EIGHT, start=1):
        witness = candidate(table, time)
        if residual(table, rank, time, witness) != 0:
            raise AssertionError(f"true witness rejected for {(rank, time)}")
        if residual(table, rank + 1, time, witness) != 1:
            raise AssertionError("mismatched rank was accepted")
        witness["rows"][time // 2][3] += 1
        if residual(table, rank, time, witness) == 0:
            raise AssertionError("tampered internal counter was accepted")
        print(f"k={rank:2d}  t={time:4d}  coordinates={8*time+5:5d}  residual=0")
    if residual(table, 1, 0, candidate(table, 0)) == 0:
        raise AssertionError("cold state incorrectly recognized as an event")
    print("All eight horizons passed, including wrong-rank and tampered-witness checks.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rank", type=int, nargs="?", help="one-based event index K")
    parser.add_argument("time", type=int, nargs="?", help="nonnegative pre-move horizon T")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--self-test", action="store_true", help="run the eight example horizons")
    mode.add_argument("--dump", action="store_true", help="emit a generated assignment as JSON")
    mode.add_argument("--read", metavar="FILE", help="evaluate an existing JSON assignment")
    args = parser.parse_args()
    table = load_table()
    if args.self_test or args.rank is None and args.time is None and not (args.dump or args.read):
        if args.rank is not None or args.time is not None:
            parser.error("--self-test takes no rank or horizon")
        self_test(table)
        return 0
    if args.rank is None or args.rank < 1 or args.time is None or args.time < 0:
        parser.error("specify a positive rank K and a nonnegative horizon T")
    if args.read:
        with open(args.read, encoding="utf-8") as stream:
            assignment = json.load(stream)
    else:
        assignment = candidate(table, args.time)
    if args.dump:
        print(json.dumps(assignment, separators=(",", ":")))
        return 0
    value = residual(table, args.rank, args.time, assignment)
    print(f"k={args.rank}  t={args.time}  coordinates={8*args.time+5}  residual={value}")
    return 0 if value == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
