"""
Minimal gate-level Boolean circuit library used by the verification scripts.

Basis: fan-in-2 gates AND and XOR plus the constants 0 and 1 (which are free
nodes, as usual).  NOT a is realised as a XOR 1 and counted as one gate.
Every gate carries a category tag so that the gates of a *stand-in*
multiplier (which merely occupies the place of the imported sub-circuit of
Hypotheses F-up and C-up) are counted separately from the gates of the reductions that
the paper actually proves.

Evaluation is bit-parallel: the value of a wire is a Python integer whose
t-th bit is the value of the wire on the t-th test vector.
"""
from collections import Counter

AND, XOR = 0, 1


class Circuit:
    def __init__(self):
        # node 0 = constant 0, node 1 = constant 1
        self.op, self.a, self.b, self.cat = [None, None], [None, None], [None, None], [None, None]
        self.inputs = []
        self._cat = "overhead"

    # ---- construction -------------------------------------------------
    def new_input(self):
        self.op.append("in"); self.a.append(None); self.b.append(None); self.cat.append(None)
        self.inputs.append(len(self.op) - 1)
        return len(self.op) - 1

    def new_inputs(self, k):
        return [self.new_input() for _ in range(k)]

    def category(self, name):
        circ = self

        class _Ctx:
            def __enter__(self_inner):
                self_inner.old = circ._cat; circ._cat = name

            def __exit__(self_inner, *exc):
                circ._cat = self_inner.old
        return _Ctx()

    def _gate(self, op, a, b):
        self.op.append(op); self.a.append(a); self.b.append(b); self.cat.append(self._cat)
        return len(self.op) - 1

    # constant folding keeps hard-wired constants from being charged as gates
    def AND(self, a, b):
        if a == 0 or b == 0: return 0
        if a == 1: return b
        if b == 1: return a
        if a == b: return a
        return self._gate(AND, a, b)

    def XOR(self, a, b):
        if a == 0: return b
        if b == 0: return a
        if a == b: return 0
        return self._gate(XOR, a, b)

    def NOT(self, a):
        if a == 0: return 1
        if a == 1: return 0
        return self._gate(XOR, a, 1)

    def OR(self, a, b):
        return self.XOR(self.XOR(a, b), self.AND(a, b))

    def MUX(self, s, a, b):
        """a if s else b"""
        return self.XOR(b, self.AND(s, self.XOR(a, b)))

    # ---- statistics ----------------------------------------------------
    def size(self):
        return sum(1 for o in self.op if o in (AND, XOR))

    def size_by_category(self):
        c = Counter()
        for o, cat in zip(self.op, self.cat):
            if o in (AND, XOR):
                c[cat] += 1
        return dict(c)

    # ---- evaluation ------------------------------------------------------
    def evaluate(self, input_words, nvec):
        """input_words[i] = integer whose bit t is the value of input i on vector t."""
        mask = (1 << nvec) - 1
        val = [0] * len(self.op)
        val[1] = mask
        for node, w in zip(self.inputs, input_words):
            val[node] = w
        op, a, b = self.op, self.a, self.b
        for i in range(2, len(op)):
            o = op[i]
            if o == AND:
                val[i] = val[a[i]] & val[b[i]]
            elif o == XOR:
                val[i] = val[a[i]] ^ val[b[i]]
        return val


def exhaustive_words(k):
    """Input words enumerating all 2^k assignments of k inputs."""
    nvec = 1 << k
    words = []
    for i in range(k):
        block = (1 << (1 << i)) - 1                      # 2^i ones
        period = 1 << (i + 1)
        w = 0
        # pattern: 2^i zeros followed by 2^i ones, repeated
        unit = block << (1 << i)
        reps = nvec // period
        for r in range(reps):
            w |= unit << (r * period)
        words.append(w)
    return words, nvec


def words_from_vectors(vectors, k):
    """vectors: list of integers (each an assignment of k input bits)."""
    words = [0] * k
    for t, v in enumerate(vectors):
        for i in range(k):
            if (v >> i) & 1:
                words[i] |= 1 << t
    return words, len(vectors)


def read_vectors(val, nodes, nvec):
    """Return for each test vector the integer formed by the given output nodes."""
    out = [0] * nvec
    for j, node in enumerate(nodes):
        bits = bin(val[node])[:1:-1]                 # little-endian string of the word
        bit = 1 << j
        for t, ch in enumerate(bits):
            if ch == "1":
                out[t] |= bit
    return out


# ======================= arithmetic building blocks =======================

def add(c, x, y, cin=0):
    """Ripple-carry addition of two little-endian bit lists; returns len=max+1 bits."""
    m = max(len(x), len(y))
    x = x + [0] * (m - len(x)); y = y + [0] * (m - len(y))
    out, carry = [], cin
    for i in range(m):
        t = c.XOR(x[i], y[i])
        out.append(c.XOR(t, carry))
        carry = c.XOR(c.AND(x[i], y[i]), c.AND(carry, t))
    out.append(carry)
    return out


def sub(c, x, y):
    """x - y on m = max(len) bits (two's complement).  Returns (difference bits, no_borrow)."""
    m = max(len(x), len(y))
    x = x + [0] * (m - len(x)); y = y + [0] * (m - len(y))
    r = add(c, x, [c.NOT(b) for b in y], cin=1)
    return r[:m], r[m]


def const_bits(value, m):
    return [(value >> i) & 1 for i in range(m)]


def cond_sub_const(c, x, p):
    """x in [0, 2p)  ->  x mod p, on len(x) bits."""
    m = len(x)
    d, ok = sub(c, x, const_bits(p, m))
    return [c.MUX(ok, d[i], x[i]) for i in range(m)]


def mul_schoolbook(c, x, y):
    """Stand-in integer multiplier (schoolbook).  Returns len(x)+len(y) bits."""
    acc = [0] * (len(x) + len(y))
    for j, yb in enumerate(y):
        if yb == 0:
            continue
        row = [c.AND(xb, yb) for xb in x]
        s = add(c, acc[j:j + len(x)], row)
        acc[j:j + len(x) + 1] = s[:len(x) + 1]
    return acc


def gf2_poly_mul_schoolbook(c, x, y):
    """Stand-in multiplier in F_2[t]: returns len(x)+len(y)-1 coefficients."""
    out = [0] * (len(x) + len(y) - 1)
    for i, xb in enumerate(x):
        for j, yb in enumerate(y):
            out[i + j] = c.XOR(out[i + j], c.AND(xb, yb))
    return out


def gf2_poly_mul_karatsuba(c, x, y, cutoff=8):
    """A second, structurally different stand-in multiplier in F_2[t]."""
    n = len(x)
    assert len(y) == n
    if n <= cutoff:
        return gf2_poly_mul_schoolbook(c, x, y)
    h = (n + 1) // 2
    x0, x1, y0, y1 = x[:h], x[h:], y[:h], y[h:]
    x1 = x1 + [0] * (h - len(x1)); y1 = y1 + [0] * (h - len(y1))
    z0 = gf2_poly_mul_karatsuba(c, x0, y0, cutoff)
    z2 = gf2_poly_mul_karatsuba(c, x1, y1, cutoff)
    xs = [c.XOR(u, v) for u, v in zip(x0, x1)]
    ys = [c.XOR(u, v) for u, v in zip(y0, y1)]
    z1 = gf2_poly_mul_karatsuba(c, xs, ys, cutoff)
    z1 = [c.XOR(c.XOR(u, v), w) for u, v, w in zip(z1, z0, z2)]
    out = [0] * (2 * n - 1 + 4 * h)
    for i, v in enumerate(z0): out[i] = c.XOR(out[i], v)
    for i, v in enumerate(z1): out[i + h] = c.XOR(out[i + h], v)
    for i, v in enumerate(z2): out[i + 2 * h] = c.XOR(out[i + 2 * h], v)
    return out[:2 * n - 1]


def decoder(c, k_bits):
    """One-hot decoder: returns 2^len(k_bits) wires, wire j is 1 iff k == j."""
    outs = [1]
    for bit in k_bits:                       # least significant bit first
        nb = c.NOT(bit)
        outs = [c.AND(o, nb) for o in outs] + [c.AND(o, bit) for o in outs]
    return outs


# ======================= fan-out reduction ================================

def fanout_reduced_graph(c, outputs):
    """
    Undirected multigraph of the circuit after the fan-out reduction of
    Lemma 2.1 (copy trees), with one extra sink vertex per output.
    Constants are not vertices (a gate fed by a constant has fan-in 1).
    Returns (number_of_vertices, edge list, source vertex ids, sink vertex ids,
             number of copy vertices).
    """
    consumers = {}
    for g in range(2, len(c.op)):
        if c.op[g] in (AND, XOR):
            for src in (c.a[g], c.b[g]):
                if src >= 2:
                    consumers.setdefault(src, []).append(("g", g))
    for j, o in enumerate(outputs):
        if o >= 2:
            consumers.setdefault(o, []).append(("t", j))
    nv = len(c.op)                       # vertex ids: original nodes, then sinks, then copies
    sink_id = {j: nv + j for j in range(len(outputs))}
    nv += len(outputs)
    edges, ncopies = [], 0
    for src, cons in consumers.items():
        targets = [(g if kind == "g" else sink_id[g]) for kind, g in cons]
        slots = [src, src]               # every vertex offers fan-out two
        while len(slots) < len(targets):
            parent = slots.pop(0)
            cp = nv; nv += 1; ncopies += 1
            edges.append((parent, cp))
            slots += [cp, cp]
        for tgt in targets:
            edges.append((slots.pop(0), tgt))
    return nv, edges, list(c.inputs), [sink_id[j] for j in range(len(outputs))], ncopies


def fanout_reduced_network(c, outputs):
    """
    The fan-out-reduced circuit of Lemma 2.1 as an explicit network that can
    be simulated edge by edge.  Vertices: original inputs and gates, one sink
    per output, and the copy vertices.  Returns a dict with
      nv, edges            -- vertex count and list of directed edges (tail, head)
      inputs, sinks        -- vertex ids of the circuit inputs and of the sinks
      copies               -- list of (copy vertex, parent vertex) in creation order per source
      provider             -- provider[(gate, slot)] / provider[("t", j)] = vertex whose out-edge feeds it
    Every vertex has at most two out-edges; every gate at most two in-edges.
    """
    consumers = {}
    for g in range(2, len(c.op)):
        if c.op[g] in (AND, XOR):
            for slot, src in enumerate((c.a[g], c.b[g])):
                if src >= 2:
                    consumers.setdefault(src, []).append((g, slot))
    for j, o in enumerate(outputs):
        assert o >= 2
        consumers.setdefault(o, []).append(("t", j))
    nv = len(c.op)
    sink_id = {j: nv + j for j in range(len(outputs))}
    nv += len(outputs)
    edges, copies, provider = [], {}, {}
    for src, cons in consumers.items():
        slots = [src, src]
        copies[src] = []
        while len(slots) < len(cons):
            parent = slots.pop(0)
            cp = nv; nv += 1
            copies[src].append((cp, parent))
            edges.append((parent, cp))
            slots += [cp, cp]
        for con in cons:
            prov = slots.pop(0)
            provider[con] = prov
            head = sink_id[con[1]] if con[0] == "t" else con[0]
            edges.append((prov, head))
    return dict(nv=nv, edges=edges, inputs=list(c.inputs),
                sinks=[sink_id[j] for j in range(len(outputs))],
                copies=copies, provider=provider, ncopies=sum(len(v) for v in copies.values()))


def simulate_network(c, net, input_words, nvec):
    """
    Run the network as a network code: every vertex emits on each out-edge a
    function of what arrives on its in-edges (gates apply their operation,
    copy vertices and sinks forward).  Returns the words received by the sinks.
    """
    mask = (1 << nvec) - 1
    val = [0] * net["nv"]
    prov, copies = net["provider"], net["copies"]
    for node, w in zip(c.inputs, input_words):
        val[node] = w
    for v in range(2, len(c.op)):
        o = c.op[v]
        if o in (AND, XOR):
            args = []
            for slot, src in enumerate((c.a[v], c.b[v])):
                if src == 1:
                    args.append(mask)                 # absorbed constant
                else:
                    args.append(val[prov[(v, slot)]])
            val[v] = (args[0] & args[1]) if o == AND else (args[0] ^ args[1])
        for cp, parent in copies.get(v, ()):
            val[cp] = val[parent]
    return [val[prov[("t", j)]] for j in range(len(net["sinks"]))]
