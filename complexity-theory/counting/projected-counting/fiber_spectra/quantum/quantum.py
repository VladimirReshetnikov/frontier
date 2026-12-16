"""Exact small quantum examples over Q(sqrt(2), i).

State-vector enumeration is a reference oracle, not the asymptotically fast
contraction algorithm in the paper. All measurements below are exact.
"""

from dataclasses import dataclass
from fractions import Fraction as F


@dataclass(frozen=True, eq=False)
class Q2:
    a: F = F(0)
    b: F = F(0)

    def __post_init__(self):
        object.__setattr__(self, 'a', F(self.a))
        object.__setattr__(self, 'b', F(self.b))

    @staticmethod
    def coerce(x):
        return x if isinstance(x, Q2) else Q2(x)

    def __add__(self, other):
        z = Q2.coerce(other)
        return Q2(self.a + z.a, self.b + z.b)

    __radd__ = __add__

    def __neg__(self):
        return Q2(-self.a, -self.b)

    def __sub__(self, other):
        return self + -Q2.coerce(other)

    def __rsub__(self, other):
        return Q2.coerce(other) + -self

    def __mul__(self, other):
        z = Q2.coerce(other)
        return Q2(self.a*z.a + 2*self.b*z.b, self.a*z.b + self.b*z.a)

    __rmul__ = __mul__

    def inverse(self):
        denominator = self.a*self.a - 2*self.b*self.b
        if not denominator:
            raise ZeroDivisionError('zero algebraic element')
        return Q2(self.a/denominator, -self.b/denominator)

    def __truediv__(self, other):
        return self * Q2.coerce(other).inverse()

    def __rtruediv__(self, other):
        return Q2.coerce(other) * self.inverse()

    def __pow__(self, n):
        if not isinstance(n, int):
            return NotImplemented
        if n < 0:
            return self.inverse() ** (-n)
        value, base = Q2(1), self
        while n:
            if n & 1:
                value *= base
            base *= base
            n >>= 1
        return value

    def __eq__(self, other):
        try:
            z = Q2.coerce(other)
        except (TypeError, ValueError):
            return False
        return self.a == z.a and self.b == z.b

    def __hash__(self):
        return hash(self.a) if not self.b else hash((self.a, self.b))

    def __bool__(self):
        return bool(self.a or self.b)

    def __int__(self):
        if self.b or self.a.denominator != 1:
            raise ValueError('not an integer')
        return int(self.a)

    def __str__(self):
        if not self.b:
            return str(self.a)
        return f'({self.a}) + ({self.b})*sqrt(2)'


@dataclass(frozen=True)
class CQ2:
    re: Q2 = Q2()
    im: Q2 = Q2()

    def __post_init__(self):
        object.__setattr__(self, 're', Q2.coerce(self.re))
        object.__setattr__(self, 'im', Q2.coerce(self.im))

    def __add__(self, z):
        return CQ2(self.re+z.re, self.im+z.im)

    def __sub__(self, z):
        return CQ2(self.re-z.re, self.im-z.im)

    def __mul__(self, z):
        if isinstance(z, CQ2):
            return CQ2(self.re*z.re-self.im*z.im, self.re*z.im+self.im*z.re)
        return CQ2(self.re*z, self.im*z)

    __rmul__ = __mul__

    def norm_squared(self):
        return self.re*self.re+self.im*self.im


def statevector(qubits, gates):
    """Start in |0...0>. Gates: H,T,X,Z,CX,CZ,CCX,CH.

    Low numbered qubits occupy low bits. CH is a controlled Hadamard,
    useful for an example with genuinely irrational collision moments.
    """
    state = [CQ2() for _ in range(1 << qubits)]
    state[0] = CQ2(1)
    root_half = Q2(0, F(1, 2))
    for gate in gates:
        kind, *ports = gate
        if len(set(ports)) != len(ports) or any(not 0 <= p < qubits for p in ports):
            raise ValueError('invalid ports')
        if kind in ('H', 'CH'):
            target = ports[-1]
            control = ports[0] if kind == 'CH' else None
            for x in range(1 << qubits):
                if (x >> target) & 1 or (control is not None and not ((x >> control) & 1)):
                    continue
                y = x | (1 << target)
                a, b = state[x], state[y]
                state[x] = (a+b)*root_half
                state[y] = (a-b)*root_half
        elif kind in ('X', 'CX', 'CCX'):
            target, controls = ports[-1], ports[:-1]
            for x in range(1 << qubits):
                if not ((x >> target) & 1) and all((x >> c) & 1 for c in controls):
                    y = x | (1 << target)
                    state[x], state[y] = state[y], state[x]
        elif kind in ('Z', 'CZ', 'T'):
            phase = CQ2(root_half, root_half) if kind == 'T' else CQ2(-1)
            for x in range(1 << qubits):
                if all((x >> c) & 1 for c in ports):
                    state[x] = state[x]*phase
        else:
            raise ValueError(f'unknown gate {kind}')
    if sum((a.norm_squared() for a in state), Q2()) != 1:
        raise AssertionError('normalization failed')
    return tuple(state)


def probabilities(qubits, gates, measured=None):
    measured = tuple(range(qubits)) if measured is None else tuple(measured)
    if len(set(measured)) != len(measured) or any(not 0 <= p < qubits for p in measured):
        raise ValueError('invalid measured set')
    result = [Q2() for _ in range(1 << len(measured))]
    for x, amplitude in enumerate(statevector(qubits, gates)):
        observed = sum(((x >> p) & 1) << i for i, p in enumerate(measured))
        result[observed] += amplitude.norm_squared()
    return tuple(result)


def moment_oracle(probabilities, fixed=None):
    fixed = dict(fixed or {})
    return lambda t: sum((p**t for x, p in enumerate(probabilities)
                          if all(((x >> bit) & 1) == state for bit, state in fixed.items())), Q2())


def real_path_gaps(qubits, gates):
    """Integer path gaps for the real H/X/Z/CX/CZ/CCX gate set.

    This explicitly expands paths independently of statevector().
    If there are h Hadamards, amplitude[x] = gap[x]/sqrt(2**h).
    """
    paths, hadamards = [(0, 1)], 0
    for gate in gates:
        kind, *ports = gate
        next_paths = []
        if kind == 'H':
            hadamards += 1
        for x, sign in paths:
            if kind == 'H':
                target = ports[0]
                old = (x >> target) & 1
                for new in (0, 1):
                    y = (x & ~(1 << target)) | (new << target)
                    next_paths.append((y, sign*(-1 if old and new else 1)))
            elif kind in ('X', 'CX', 'CCX'):
                y = x ^ (1 << ports[-1]) if all((x >> c) & 1 for c in ports[:-1]) else x
                next_paths.append((y, sign))
            elif kind in ('Z', 'CZ'):
                next_paths.append((x, sign*(-1 if all((x >> c) & 1 for c in ports) else 1)))
            else:
                raise ValueError('this oracle supports real signed-path gates only')
        paths = next_paths
    gaps = [0 for _ in range(1 << qubits)]
    for x, sign in paths:
        gaps[x] += sign
    return tuple(gaps), hadamards, tuple(paths)
