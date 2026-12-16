"""Finite reference for cycle-surplus tensor compilation; not a SAT contractor.

All code is standard-library Python. Tensor tables use little-endian port order.
Parallel edges are allowed; loops are absorbed by every contraction operation.
"""
from dataclasses import dataclass
from math import isqrt


@dataclass
class Node:
    ports: list[int]
    values: list[int]
    height: int = 0


@dataclass
class Graph:
    nodes: list[Node]
    edges: list[tuple[int, int]]

    def components(self):
        unseen = set(range(len(self.nodes)))
        result = []
        while unseen:
            root = min(unseen)
            unseen.remove(root)
            todo, component = [root], []
            while todo:
                v = todo.pop()
                component.append(v)
                for e in self.nodes[v].ports:
                    a, b = self.edges[e]
                    w = b if a == v else a
                    if w in unseen:
                        unseen.remove(w)
                        todo.append(w)
            result.append(component)
        return result

    def beta(self):
        return len(self.edges) - len(self.nodes) + len(self.components())

    def degree(self):
        return max((len(n.ports) for n in self.nodes), default=0)

    def check(self):
        for v, node in enumerate(self.nodes):
            assert len(node.values) == 1 << len(node.ports)
            assert all(0 <= x <= 1 << node.height for x in node.values)
            assert len(node.ports) == len(set(node.ports))
            for e in node.ports:
                assert v in self.edges[e]
        for e, (u, v) in enumerate(self.edges):
            assert u != v
            assert self.nodes[u].ports.count(e) == self.nodes[v].ports.count(e) == 1
        return True


def direct_count(n, clauses):
    return sum(all(any(((x >> (abs(lit) - 1)) & 1) == (lit > 0)
                       for lit in clause) for clause in clauses)
               for x in range(1 << n))


def initial_graph(n, clauses):
    normalized = set()
    for clause in clauses:
        literals = set(clause)
        assert all(1 <= abs(x) <= n for x in literals)
        if any(-x in literals for x in literals):
            continue
        if not literals:
            return Graph([], []), 0, {"L": 0, "beta": 0}
        assert len(literals) <= 3
        normalized.add(tuple(sorted(literals, key=lambda x: (abs(x), x))))
    clauses = sorted(normalized)
    active = sorted({abs(x) for clause in clauses for x in clause})
    nodes, edges = [Node([], []) for _ in clauses], []
    signs = [[] for _ in clauses]

    def add(u, v):
        e = len(edges)
        edges.append((u, v))
        nodes[u].ports.append(e)
        nodes[v].ports.append(e)

    for variable in active:
        occurrences = [(j, x > 0) for j, clause in enumerate(clauses)
                       for x in clause if abs(x) == variable]
        d = len(occurrences)
        ids = list(range(len(nodes), len(nodes) + max(1, d - 2)))
        nodes.extend(Node([], []) for _ in ids)
        for u, v in zip(ids, ids[1:]):
            add(u, v)
        pointer = 0
        for v in ids:
            capacity = 3 - len(nodes[v].ports)
            for j, sign in occurrences[pointer:pointer + capacity]:
                add(v, j)
                signs[j].append(sign)
                pointer += 1
        assert pointer == d
    for v, node in enumerate(nodes):
        d = len(node.ports)
        if v < len(clauses):
            node.values = [int(any(((mask >> j) & 1) == sign
                                   for j, sign in enumerate(signs[v])))
                           for mask in range(1 << d)]
        else:
            node.values = [int(mask in (0, (1 << d) - 1)) for mask in range(1 << d)]
    graph = Graph(nodes, edges)
    graph.check()
    L = sum(map(len, clauses))
    assert len(edges) <= 2 * L and graph.degree() <= 3
    assert graph.beta() == L - len(active) - len(clauses) + len(graph.components())
    return graph, 1 << (n - len(active)), {
        "L": L, "n_active": len(active), "m": len(clauses), "beta": graph.beta(),
    }


def block_table(graph, vertices, boolean=False):
    vertices = set(vertices)
    incident = sorted({e for v in vertices for e in graph.nodes[v].ports})
    internal = [e for e in incident if all(v in vertices for v in graph.edges[e])]
    boundary = [e for e in incident if e not in internal]
    values = []
    for outer in range(1 << len(boundary)):
        assignment = {e: (outer >> i) & 1 for i, e in enumerate(boundary)}
        answer = 0
        for inner in range(1 << len(internal)):
            assignment.update({e: (inner >> i) & 1 for i, e in enumerate(internal)})
            term = 1
            for v in vertices:
                node = graph.nodes[v]
                index = sum(assignment[e] << i for i, e in enumerate(node.ports))
                term *= node.values[index]
                if not term:
                    break
            answer += term
            if boolean and answer:
                answer = 1
                break
        values.append(answer)
    return boundary, internal, values


def exact_contraction(graph):
    boundary, internal, values = block_table(graph, range(len(graph.nodes)))
    assert not boundary
    return values[0]


def quotient(graph, blocks, boolean=False):
    assert sorted(v for block in blocks for v in block) == list(range(len(graph.nodes)))
    owner = {v: b for b, block in enumerate(blocks) for v in block}
    edges, mapping = [], {}
    for e, (u, v) in enumerate(graph.edges):
        if owner[u] != owner[v]:
            mapping[e] = len(edges)
            edges.append((owner[u], owner[v]))
    nodes = []
    for block in blocks:
        boundary, internal, values = block_table(graph, block, boolean)
        height = 0 if boolean else len(internal) + sum(graph.nodes[v].height for v in block)
        nodes.append(Node([mapping[e] for e in boundary], values, height))
    result = Graph(nodes, edges)
    result.check()
    return result


def remove_scalar_nodes(graph, boolean=False):
    keep = [v for v, node in enumerate(graph.nodes) if node.ports]
    scalar = 1
    for node in graph.nodes:
        if not node.ports:
            scalar *= node.values[0]
    mapping = {v: i for i, v in enumerate(keep)}
    result = Graph([graph.nodes[v] for v in keep], [(mapping[u], mapping[v]) for u, v in graph.edges])
    return result, int(bool(scalar)) if boolean else scalar


def decision_core(graph):
    scalar, reductions = 1, 0
    while True:
        graph, value = remove_scalar_nodes(graph, True)
        scalar *= value
        if not scalar:
            return Graph([], []), 0, reductions
        v = next((v for v, node in enumerate(graph.nodes) if len(node.ports) <= 2), None)
        if v is None:
            break
        e = graph.nodes[v].ports[0]
        a, b = graph.edges[e]
        u = b if a == v else a
        before = graph.beta()
        blocks = [[x] for x in range(len(graph.nodes)) if x not in (u, v)] + [[u, v]]
        graph = quotient(graph, blocks, True)
        assert graph.degree() <= 3 and graph.beta() <= before
        reductions += 1
    assert all(len(node.ports) == 3 for node in graph.nodes)
    assert len(graph.nodes) <= 2 * graph.beta() and len(graph.edges) <= 3 * graph.beta()
    return graph, scalar, reductions


def integer_core(graph):
    """The same reductions preserve exact counts when entries become integers.

    The potential sum(node.height)+len(edges) never increases. This is the
    precision accounting needed by the weighted-core digit lift.
    """
    scalar, reductions = 1, 0
    potential = sum(n.height for n in graph.nodes) + len(graph.edges)
    while True:
        graph, value = remove_scalar_nodes(graph, False)
        scalar *= value
        if not scalar:
            return Graph([], []), 0, reductions
        v = next((v for v, node in enumerate(graph.nodes) if len(node.ports) <= 2), None)
        if v is None:
            break
        e = graph.nodes[v].ports[0]
        a, b = graph.edges[e]
        u = b if a == v else a
        before_beta = graph.beta()
        before_potential = sum(n.height for n in graph.nodes) + len(graph.edges)
        blocks = [[x] for x in range(len(graph.nodes)) if x not in (u, v)] + [[u, v]]
        graph = quotient(graph, blocks, False)
        assert graph.degree() <= 3 and graph.beta() <= before_beta
        assert sum(n.height for n in graph.nodes) + len(graph.edges) == before_potential
        reductions += 1
    assert all(len(node.ports) == 3 for node in graph.nodes)
    assert len(graph.nodes) <= 2 * graph.beta() and len(graph.edges) <= 3 * graph.beta()
    assert sum(n.height for n in graph.nodes) + len(graph.edges) <= potential
    return graph, scalar, reductions


def tree_blocks(graph, threshold):
    assert threshold >= 2
    blocks = []
    for component in graph.components():
        root = min(component)
        children = {v: [] for v in component}
        parent, order = {root: None}, [root]
        for v in order:
            for e in graph.nodes[v].ports:
                a, b = graph.edges[e]
                w = b if a == v else a
                if w not in parent:
                    parent[w] = v
                    children[v].append(w)
                    order.append(w)
        residual = {}
        for v in reversed(order):
            group = [v]
            for w in children[v]:
                group.extend(residual[w])
            assert len(group) <= 3 * threshold - 2
            if len(group) >= threshold:
                blocks.append(group)
                residual[v] = []
            else:
                residual[v] = group
        if residual[root]:
            blocks.append(residual[root])
    return blocks


def bipartize(graph):
    colors = []
    for v, node in enumerate(graph.nodes):
        counts = [0, 0]
        for e in node.ports:
            u, w = graph.edges[e]
            other = w if u == v else u
            if other < v:
                counts[colors[other]] += 1
        colors.append(0 if counts[1] >= counts[0] else 1)
    cut = sum(colors[u] != colors[v] for u, v in graph.edges)
    assert 2 * cut >= len(graph.edges)
    nodes = [Node([], n.values[:], n.height) for n in graph.nodes]
    edges, portmap = [], {}
    for e, (u, v) in enumerate(graph.edges):
        j = len(edges)
        if colors[u] != colors[v]:
            edges.append((u, v))
            portmap[e, u] = portmap[e, v] = j
        else:
            w = len(nodes)
            nodes.append(Node([j, j + 1], [1, 0, 0, 1]))
            colors.append(1 - colors[u])
            edges.extend([(u, w), (w, v)])
            portmap[e, u], portmap[e, v] = j, j + 1
    for v, node in enumerate(graph.nodes):
        nodes[v].ports = [portmap[e, v] for e in node.ports]
    result = Graph(nodes, edges)
    result.check()
    assert all(colors[u] != colors[v] for u, v in edges)
    assert 2 * len(edges) <= 3 * len(graph.edges)
    return result


def digit_parameters(graph, b=None):
    heights = [node.height for node in graph.nodes if node.height]
    A, K = sum(heights), len(heights)
    if b is None:
        ratio = (A + K - 1) // K if K else 1
        b = isqrt(ratio)
        b += int(b * b < ratio)
    b = max(1, b)
    degree = sum(a // b for a in heights)
    P = len(graph.edges) + K * b + sum((a // b).bit_length() for a in heights) + 1
    return {"b": b, "P": P, "ell": degree + 1, "A": A, "K": K,
            "M": len(graph.edges), "s_arithmetic": max(P, degree + 1)}


def digits(value, b):
    answer, mask = [], (1 << b) - 1
    while value:
        answer.append(value & mask)
        value >>= b
    return answer or [0]


def poly_mul(a, b, length):
    result = [0] * min(length, len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b[:length - i]):
            result[i + j] += x * y
    return result


def digit_contraction(graph, params):
    b, ell = params["b"], params["ell"]
    result = [0] * ell
    for mask in range(1 << len(graph.edges)):
        term = [1]
        for node in graph.nodes:
            index = sum(((mask >> e) & 1) << j for j, e in enumerate(node.ports))
            term = poly_mul(term, digits(node.values[index], b), ell)
            if not any(term):
                break
        for i, value in enumerate(term):
            result[i] += value
    assert all(x < 1 << params["P"] for x in result)
    return result


def decode(coefficients, b):
    return sum(x << (b * i) for i, x in enumerate(coefficients))


def implicit_block_entry(graph, vertices, boundary_assignment):
    """One exact block entry, without materializing its boundary table.

    Uses O(t) assignment bits and polynomial-length integer accumulators.
    Compute this complete integer before taking base-2**b digits.
    """
    vertices = tuple(vertices)
    vertex_set = set(vertices)
    incident = sorted({e for v in vertices for e in graph.nodes[v].ports})
    internal = [e for e in incident
                if all(v in vertex_set for v in graph.edges[e])]
    boundary = set(incident) - set(internal)
    if set(boundary_assignment) != boundary:
        raise ValueError("Boundary assignment has incorrect edge set")
    if any(x not in (0, 1) for x in boundary_assignment.values()):
        raise ValueError("Boundary values must be bits")
    assignment = dict(boundary_assignment)
    total = 0
    for mask in range(1 << len(internal)):
        for j, edge in enumerate(internal):
            assignment[edge] = (mask >> j) & 1
        term = 1
        for v in vertices:
            node = graph.nodes[v]
            index = sum(assignment[e] << j for j, e in enumerate(node.ports))
            term *= node.values[index]
            if not term:
                break
        total += term
    return total
