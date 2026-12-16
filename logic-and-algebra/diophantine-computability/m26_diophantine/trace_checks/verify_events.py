#!/usr/bin/env python3
"""Read the literal Stair26 table and check finite blank-tape event claims."""

import argparse
import hashlib
import re
from pathlib import Path


TABLE = Path(__file__).with_name("machine.tm")
TABLE_SHA256 = "4a83bbd1deb4e2a7d264c001c9a55857c7e83ffbb8674df8aa6ce3ae0ad4d291"
FIRST_EIGHT = [(11, 3), (15, 5), (55, 7), (59, 9),
               (187, 11), (191, 13), (1157, 15), (1161, 17)]


def load_table():
    raw = TABLE.read_bytes()
    if hashlib.sha256(raw).hexdigest() != TABLE_SHA256:
        raise ValueError("machine.tm differs from the published Stair26 table")
    entry, *rows = raw.decode("ascii").splitlines()
    if entry != "entry=0" or len(rows) != 26:
        raise ValueError("unexpected table header or number of states")
    table = []
    for expected, row in enumerate(rows):
        number, *arms = row.split()
        if int(number) != expected or len(arms) != 2:
            raise ValueError(f"invalid row {row!r}")
        parsed = []
        for arm in arms:
            match = re.fullmatch(r"([01])([LR])([0-9]+)", arm)
            if not match or int(match[3]) >= len(rows):
                raise ValueError(f"invalid instruction {arm!r}")
            parsed.append((int(match[1]), match[2], int(match[3])))
        table.append(parsed)
    return table


def bit_trace(table, last):
    """Yield (time, state, head position, read bit) including time last."""
    state = head = left = right = 0
    for time in range(last + 1):
        read = right % 2
        yield time, state, head, read
        write, direction, state = table[state][read]
        tail = right // 2
        if direction == "R":
            left, right = 2 * left + write, tail
            head += 1
        else:
            left, right = left // 2, (left % 2) + 2 * write + 4 * tail
            head -= 1


def sparse_trace(table, last):
    """Independent two-sided tape implementation for comparison."""
    state = head = 0
    ones = set()
    for time in range(last + 1):
        read = int(head in ones)
        yield time, state, head, read
        write, direction, state = table[state][read]
        if write:
            ones.add(head)
        else:
            ones.discard(head)
        head += 1 if direction == "R" else -1


def marked(state, read):
    return state == 11 and read == 0


def event_count_through(table, last):
    count = 0
    final_mark = False
    for _, state, _, read in bit_trace(table, last):
        final_mark = marked(state, read)
        count += final_mark
    return count, final_mark


def check_rank(table, rank, time):
    count, final_mark = event_count_through(table, time)
    return final_mark and count == rank


def self_test(table):
    last = FIRST_EIGHT[-1][0]
    events = []
    saw_silent_arm = False
    for bit, sparse in zip(bit_trace(table, last), sparse_trace(table, last)):
        if bit != sparse:
            raise AssertionError(f"tape representations diverged at {bit} {sparse}")
        time, state, head, read = bit
        if marked(state, read):
            events.append((time, head))
        saw_silent_arm |= state == 11 and read == 1
    if events != FIRST_EIGHT or not saw_silent_arm:
        raise AssertionError("event times, positions, or silent-arm coverage differ")
    for rank, (time, _) in enumerate(events, start=1):
        if not check_rank(table, rank, time) or check_rank(table, rank + 1, time):
            raise AssertionError(f"rank test failed at t={time}")
        if check_rank(table, rank, time - 1):
            raise AssertionError(f"event admitted too early at t={time-1}")
    if check_rank(table, 1, 0):
        raise AssertionError("initial configuration incorrectly marked")
    print(f"Both simulators agree at all {last + 1} configurations through t={last}.")
    print("The 11/read-1 arm occurred and was silent. All eight rank checks passed.")
    print("Pre-move times:", " ".join(str(t) for t, _ in events))
    print("Head positions:", " ".join(str(h) for _, h in events))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--self-test", action="store_true", help="run finite checks (default)")
    mode.add_argument("--list", type=int, metavar="T", help="list all events through time T")
    mode.add_argument("--check", nargs=2, type=int, metavar=("K", "T"),
                      help="check whether the K-th event occurs exactly at T (K starts at 1)")
    args = parser.parse_args()
    table = load_table()
    if args.check is not None:
        rank, time = args.check
        if rank < 1 or time < 0:
            parser.error("the rank must be positive and time nonnegative")
        correct = check_rank(table, rank, time)
        print(f"Event {rank} at pre-move time {time}: {correct}")
        return 0 if correct else 1
    if args.list is not None:
        if args.list < 0:
            parser.error("time must be nonnegative")
        print("rank\ttime\thead")
        rank = 0
        for time, state, head, read in bit_trace(table, args.list):
            if marked(state, read):
                rank += 1
                print(f"{rank}\t{time}\t{head}")
        return 0
    self_test(table)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
