#!/usr/bin/env python3
"""Generate fixed M26 quartics as literal sums of squared sparse residuals.

Only Python's standard library is required. Each variable ranges over N including
zero. Each monomial [c, u, v] denotes c*u*v, [c, u] denotes c*u, and [c] denotes
the integer c. The emitted polynomial is the sum of the residuals squared.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent


class Expr:
    """An integer polynomial for a single gate constraint."""

    def __init__(self, terms):
        self.terms = {key: val for key, val in terms.items() if val}

    def __add__(self, other):
        terms = self.terms.copy()
        for key, val in as_expr(other).terms.items():
            terms[key] = terms.get(key, 0) + val
        return Expr(terms)

    __radd__ = __add__

    def __neg__(self):
        return Expr({key: -val for key, val in self.terms.items()})

    def __sub__(self, other):
        return self + (-as_expr(other))

    def __rsub__(self, other):
        return as_expr(other) + (-self)

    def __mul__(self, other):
        out = {}
        for key, val in self.terms.items():
            for key2, val2 in as_expr(other).terms.items():
                k = tuple(sorted(key + key2))
                out[k] = out.get(k, 0) + val * val2
        return Expr(out)

    __rmul__ = __mul__


def as_expr(value):
    return value if isinstance(value, Expr) else Expr({(): value})


def sum_expr(values):
    return sum(values, as_expr(0))


class System:
    def __init__(self):
        self.names = []
        self.known = set()
        self.residuals = []

    def var(self, label):
        if label in self.known:
            raise ValueError(f"Duplicate variable {label}")
        self.names.append(label)
        self.known.add(label)
        return Expr({(label,): 1})

    def equal(self, left, right):
        residual = as_expr(left) - right
        if any(len(m) > 2 for m in residual.terms):
            raise ValueError("Gate constraint exceeds degree two")
        if residual.terms:
            self.residuals.append([[c, *m] for m, c in sorted(residual.terms.items())])

    def wire(self, label, expression):
        node = self.var(label)
        self.equal(node, expression)
        return node

    def le(self, label, small, large):
        self.equal(small + self.var(label), large)

    def congruent(self, label, left, right, modulus):
        # The difference of two naturals represents an arbitrary integer quotient.
        quotient = self.var(label + "_plus") - self.var(label + "_minus")
        self.equal(left - right, modulus * quotient)

    def norm(self, label, a, x, y):
        ay = self.wire(label + "_ay", a * y)
        self.equal(x*x + y*y, ay*ay + 1)

    def power(self, label, base, exponent):
        """Graph m=base^exponent. Callers use base>=1 and exponent>=0.

        We represent base*m=base^(exponent+1), so only the positive-index
        branches of the published Pell and power characterizations are needed.
        """
        def v(suffix):
            return self.var(label + "_" + suffix)

        def suffix(s):
            return label + "_" + s

        m = v("value")
        k = exponent + 1
        target = self.wire(suffix("target"), base * m)
        w, a, tau, z, x, y = (v(s) for s in ("w", "a", "tau", "z", "x", "y"))
        u, h, s, r, b = (v(k) for k in ("u", "h", "s", "r", "b"))
        self.le(suffix("abase"), 2, a)
        self.le(suffix("bbase"), 2, b)
        self.le(suffix("index_bound"), k, y)
        self.norm(suffix("indexed"), a, x, y)
        self.norm(suffix("second"), a, u, h)
        self.norm(suffix("third"), b, s, r)
        self.congruent(suffix("b_one"), b, 1, 4*y)
        self.congruent(suffix("b_a"), b, a, u)
        self.le(suffix("h_pos"), 1, h)
        yy = self.wire(suffix("ysquared"), y*y)
        self.equal(h, yy * v("multiple"))
        self.congruent(suffix("s_x"), s, x, u)
        self.congruent(suffix("r_k"), r, k, 4*y)
        # In the source power criterion this is truncated subtraction.
        # Its Pell norm with a>1 forces a>=w+1>base-1.
        self.le(suffix("diff"), base, a)
        self.congruent(suffix("pow_cong"), x, y*(a-base) + target, tau)
        self.equal(2*a*base, tau + base*base + 1)
        self.le(suffix("target_lt"), target + 1, tau)
        self.le(suffix("w_base"), base, w)
        self.le(suffix("w_k"), k, w)
        wz = self.wire(suffix("wz"), w*z)
        self.norm(suffix("last"), w+1, a, wz)
        return m

    def choose(self, label, n, k):
        """The k-th base-Q digit of (Q+1)^n where Q=2^n+1."""
        q = self.power(label + "_two_n", as_expr(2), n) + 1
        top = self.power(label + "_top", q + 1, n)
        unit = self.power(label + "_unit", q, k)
        hi, digit, lo = (self.var(label + "_" + s) for s in ("hi", "digit", "lo"))
        block = self.wire(label + "_block", q*hi + digit)
        self.equal(top, unit * block + lo)
        self.le(label + "_digit_bound", digit + 1, q)
        self.le(label + "_lo_bound", lo + 1, unit)
        return digit

    def concat(self, label, digits, radix):
        # digits[0] is the least significant base-radix digit.
        value = digits[-1]
        for i in reversed(range(len(digits)-1)):
            value = self.wire(f"{label}_{i}", value*radix + digits[i])
        return value


def load_machine(folder=HERE):
    data = (folder / "machine.tm").read_bytes()
    event_data = (folder / "events.tsv").read_bytes()
    expected_table = "4a83bbd1deb4e2a7d264c001c9a55857c7e83ffbb8674df8aa6ce3ae0ad4d291"
    expected_events = "f5b434ff221108f78e0e9aa74722c7ad4ac04b83b1071ba6c79e275030101d73"
    if hashlib.sha256(data).hexdigest() != expected_table or hashlib.sha256(event_data).hexdigest() != expected_events:
        raise ValueError("Input does not match the M26 repository checksums")
    entry, *rows = data.decode().splitlines()
    table = {}
    for line in rows:
        state, *arms = line.split()
        for read, arm in enumerate(arms):
            match = re.fullmatch(r"([01])([LR])([0-9]+)", arm)
            write, direction, target = match.groups()
            table[int(state), read] = (int(write), direction, int(target))
    events = list(csv.DictReader(event_data.decode().splitlines(), delimiter="\t"))
    beep, = events
    return int(entry.split("=")[1]), table, (int(beep["state"]), int(beep["read"]))


def build(ranked):
    entry, table, beep = load_machine()
    sys = System()
    t = sys.var("time")
    rank = sys.var("rank") if ranked else None
    initial = sys.power("origin", as_expr(2), t + 1)
    left_shift = sys.wire("left_shift", initial * initial)
    radix = 2 * left_shift
    right_shift = 2 * radix
    last = sys.power("last_row", radix, t)
    limit = sys.wire("limit", radix * last)
    tape = sys.var("tape")
    complement = sys.var("complement")
    sys.equal(tape + complement, limit - 1)
    events = {}
    keys = sorted(table)
    for q, a in keys:
        events[q, a] = sys.var(f"arm_{q}_{a}")
        sys.le(f"arm_bound_{q}_{a}", events[q, a] + 1, limit)
    # The bit masks for the two read symbols are complementary below limit.
    bottom = sys.concat("subset_bottom", [events[key] for key in keys], limit)
    top = sys.concat("subset_top", [tape if key[1] else complement for key in keys], limit)
    parity = sys.choose("lucas", top, bottom)
    sys.equal(parity, 2 * sys.var("lucas_half") + 1)
    for q in sorted({key[0] for key in keys}):
        left = sum_expr(events[key] for key in keys if table[key][1:] == ("L", q))
        right = sum_expr(events[key] for key in keys if table[key][1:] == ("R", q))
        incoming = left_shift*left + right_shift*right + (initial if q == entry else 0)
        sys.congruent(f"head_{q}", events[q, 0] + events[q, 1], incoming, limit)
    # Source-state time convention. The marked transition at time t is included.
    delta = sum_expr((table[key][0] - key[1]) * events[key] for key in keys)
    sys.congruent("tape_update", tape, radix * (tape + delta), limit)
    sys.le("marked_in_last_row", last, events[beep])
    if ranked:
        mask = events[beep]
        central = sys.choose("central", 2*mask, mask)
        rank_power = sys.power("rank_power", as_expr(2), rank)
        sys.equal(central, rank_power*(2*sys.var("central_odd_half") + 1))
    parameters = ["time", "rank"] if ranked else ["time"]
    return {
        "format": "Integer polynomial P = sum_i residual_i^2; each monomial [c,v1,...,vk] means c*v1*...*vk.",
        "domain": "All variables and parameters are nonnegative integers.",
        "parameters": parameters, "variables": sys.names,
        "degree": 4, "residuals": sys.residuals,
    }


def expand(data):
    """Combine equal monomials to give all the coefficients of the ordinary quartic."""
    index = {name: i for i, name in enumerate(data["variables"])}
    coefficients = {}
    for residual in data["residuals"]:
        terms = [(c, tuple(index[v] for v in names)) for c, *names in residual]
        for i, (a, left) in enumerate(terms):
            for j, (b, right) in enumerate(terms[:i+1]):
                key = tuple(sorted(left + right))
                coefficients[key] = coefficients.get(key, 0) + a*b*(1 if i == j else 2)
    return {
        "format": "Sum of the listed monomials. [c,i,j,...] means c*x_i*x_j*..., with zero-based variable indices.",
        "domain": data["domain"], "parameters": data["parameters"], "variables": data["variables"],
        "terms": [[c, *key] for key, c in sorted(coefficients.items()) if c],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for ranked, name in [(False, "event_time"), (True, "event_rank_time")]:
        data = build(ranked)
        path = args.out / (name + ".json")
        path.write_text(json.dumps(data, separators=(",", ":")) + "\n", encoding="utf-8")
        expanded = expand(data)
        expanded_path = args.out / (name + ".expanded.json")
        expanded_path.write_text(json.dumps(expanded, separators=(",", ":")) + "\n", encoding="utf-8")
        print(f"{expanded_path.name}: {len(expanded['terms'])} nonzero monomials")
        print(f"{path.name}: {len(data['variables'])} coordinates including "
              f"{len(data['parameters'])} parameters, {len(data['residuals'])} squared residuals")


if __name__ == "__main__":
    main()
