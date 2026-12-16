"""
Fixed-binary-alphabet and probabilistic two-way automata constructions and
block-boundary contraction compilers (Theorems 1.1 and 1.2):
  1. Sakoda-Sipser One-Way Liveness OWL_h over growing alphabet R_{[h]} (1NFA, h+3 states).
  2. Two-pass binary 2NFA M_h^{bin} (2*h^2 + 12*h + 2 states over {0, 1}) and
     one-way binary 1NFA N_h^{bin} (3*h^3 + h^2 + 2 states over {0, 1}).
  3. Exact Block-Boundary Automaton Contraction Compilers converting any s-state
     binary 2DFA or 2NFA over {0, 1} into a (2s + 2)-state 2DFA or 2NFA over R_{[h]}.
  4. Endmarker-Synchronized Coin-Clock 2PFA (h + 5 states) solved via exact Markov
     absorption systems (I - Q)^{-1} R to certify one-sided error (0, >= 4/5).
"""

from __future__ import annotations
from collections import deque
from fractions import Fraction
from typing import Dict, FrozenSet, List, Optional, Set, Tuple
import numpy as np

LEFT_END = "<"
RIGHT_END = ">"


def relation_compose(h: int, R1: FrozenSet[Tuple[int, int]], R2: FrozenSet[Tuple[int, int]]) -> FrozenSet[Tuple[int, int]]:
    out = set()
    for a, b in R1:
        for b2, c in R2:
            if b == b2:
                out.add((a, c))
    return frozenset(out)


def is_in_owl(h: int, word: List[FrozenSet[Tuple[int, int]]]) -> bool:
    if not word:
        return h >= 1
    cur = frozenset((i, i) for i in range(h))
    for R in word:
        cur = relation_compose(h, cur, R)
        if not cur:
            return False
    return len(cur) > 0


def encode_relation_row_delimited(h: int, R: FrozenSet[Tuple[int, int]]) -> str:
    """
    Row-delimited 2-bit block code tilde{enc}_h(R) in {0, 1}^{2*h^2 + 2*h + 2}:
      B = '11' (block start),
      0 = '00', 1 = '01' (h entries per row),
      R = '10' (row terminator after each of the h rows).
    """
    parts = ["11"]
    for i in range(h):
        for j in range(h):
            parts.append("01" if (i, j) in R else "00")
        parts.append("10")
    return "".join(parts)


def encode_relation_flat(h: int, R: FrozenSet[Tuple[int, int]]) -> str:
    """
    Flat 2-bit block code enc_h(R) in {0, 1}^{2*h^2 + 2} for one-way 1NFA N_h^{bin}:
      Header = '10', followed by h^2 pairs ('00' or '01').
    """
    parts = ["10"]
    for i in range(h):
        for j in range(h):
            parts.append("01" if (i, j) in R else "00")
    return "".join(parts)


class TwoWayNFA:
    """
    Standard read-only 2NFA (and 2DFA when deterministic) over finite alphabet Sigma
    with endmarkers '<' (index 0) and '>' (index len(w) + 1).
    Moves are in {-1, 0, +1}. Acceptance is by reaching any state in `accept_states`
    in a finite number of steps (infinite loops and missing transitions do not accept).
    """

    def __init__(
        self,
        states: Set[str],
        initial_state: str,
        accept_states: Set[str],
        transitions: Dict[Tuple[str, str], List[Tuple[str, int]]],
    ):
        self.states = set(states)
        assert initial_state in self.states
        assert accept_states.issubset(self.states)
        self.initial_state = initial_state
        self.accept_states = set(accept_states)
        self.transitions = transitions

    def num_states(self) -> int:
        return len(self.states)

    def is_deterministic(self) -> bool:
        return all(len(v) <= 1 for v in self.transitions.values())

    def accepts(self, symbols: List[str]) -> bool:
        tape = [LEFT_END] + list(symbols) + [RIGHT_END]
        n_tape = len(tape)
        start = (self.initial_state, 0)
        if self.initial_state in self.accept_states:
            return True
        visited = {start}
        q = deque([start])
        while q:
            st, pos = q.popleft()
            sym = tape[pos]
            for nxt_st, mv in self.transitions.get((st, sym), []):
                nxt_pos = pos + mv
                if nxt_pos < 0 or nxt_pos >= n_tape:
                    continue
                if nxt_st in self.accept_states:
                    return True
                cfg = (nxt_st, nxt_pos)
                if cfg not in visited:
                    visited.add(cfg)
                    q.append(cfg)
        return False


def build_binary_2nfa_for_owl(h: int) -> TwoWayNFA:
    """
    Theorem 1.1(a): Builds the exact (2*h^2 + 12*h + 2)-state 2NFA M_h^{bin} over {0, 1}
    recognizing tilde{L}_h^{bin} = { tilde{Enc}(w) : w in OWL_h }.
    """
    assert h >= 2
    states: Set[str] = set()
    trans: Dict[Tuple[str, str], List[Tuple[str, int]]] = {}

    def add(s: str, sym: str, ns: str, mv: int) -> None:
        states.add(s)
        states.add(ns)
        trans.setdefault((s, sym), []).append((ns, mv))

    # Pass 1: Deterministic well-formedness sweep (< -> > -> <)
    add("P1_Start", LEFT_END, "P1_Blk0", +1)
    add("P1_Blk0", RIGHT_END, "P1_Rewind", -1)
    add("P1_Blk0", "1", "P1_Blk1", +1)
    add("P1_Blk1", "1", "P1_Data0_0_0", +1)

    for r in range(h):
        for c in range(h):
            s0 = f"P1_Data0_{r}_{c}"
            s1 = f"P1_Data1_{r}_{c}"
            add(s0, "0", s1, +1)
            nxt = f"P1_Data0_{r}_{c+1}" if (c + 1 < h) else f"P1_RowEnd0_{r}"
            add(s1, "0", nxt, +1)
            add(s1, "1", nxt, +1)
        re0 = f"P1_RowEnd0_{r}"
        re1 = f"P1_RowEnd1_{r}"
        add(re0, "1", re1, +1)
        nxt_row = f"P1_Data0_{r+1}_0" if (r + 1 < h) else "P1_Blk0"
        add(re1, "0", nxt_row, +1)

    add("P1_Rewind", "0", "P1_Rewind", -1)
    add("P1_Rewind", "1", "P1_Rewind", -1)
    for p in range(h):
        add("P1_Rewind", LEFT_END, f"P2_Boundary_{p}", +1)

    # Pass 2: One-way nondeterministic relation-path check (< -> >)
    states.add("q_acc")
    for p in range(h):
        b_st = f"P2_Boundary_{p}"
        ab_st = f"P2_AfterB1_{p}"
        add(b_st, RIGHT_END, "q_acc", 0)
        add(b_st, "1", ab_st, +1)
        entry_after_hdr = "P2_InRow0_0" if p == 0 else f"P2_SkipEven_{p}"
        add(ab_st, "1", entry_after_hdr, +1)

    for rem in range(1, h):
        se = f"P2_SkipEven_{rem}"
        sd1 = f"P2_SkipData1_{rem}"
        sr1 = f"P2_SkipRow1_{rem}"
        add(se, "0", sd1, +1)
        add(sd1, "0", se, +1)
        add(sd1, "1", se, +1)
        add(se, "1", sr1, +1)
        after_skip = f"P2_SkipEven_{rem - 1}" if rem > 1 else "P2_InRow0_0"
        add(sr1, "0", after_skip, +1)

    for c in range(h):
        ir0 = f"P2_InRow0_{c}"
        ir1 = f"P2_InRow1_{c}"
        add(ir0, "0", ir1, +1)
        if c + 1 < h:
            add(ir1, "0", f"P2_InRow0_{c + 1}", +1)
            add(ir1, "1", f"P2_InRow0_{c + 1}", +1)
        add(ir1, "1", f"P2_SeekBlkEven_{c}", +1)

    for q in range(h):
        sbe = f"P2_SeekBlkEven_{q}"
        so0 = f"P2_SeekOdd0_{q}"
        so1 = f"P2_SeekOdd1_{q}"
        add(sbe, RIGHT_END, "q_acc", 0)
        add(sbe, "0", so0, +1)
        add(so0, "0", sbe, +1)
        add(so0, "1", sbe, +1)
        add(sbe, "1", so1, +1)
        add(so1, "0", sbe, +1)
        nxt_blk_target = "P2_InRow0_0" if q == 0 else f"P2_SkipEven_{q}"
        add(so1, "1", nxt_blk_target, +1)

    expected_count = 2 * h * h + 12 * h + 2
    assert len(states) == expected_count, f"Expected {expected_count} states, got {len(states)}"
    return TwoWayNFA(states, "P1_Start", {"q_acc"}, trans)


def build_binary_1nfa_for_owl(h: int) -> TwoWayNFA:
    """
    Theorem 1.1(a): Builds the exact (3*h^3 + h^2 + 2)-state ONE-WAY 1NFA N_h^{bin}
    (only +1/0 moves, zero left moves!) over {0, 1} recognizing L_h^{bin}.
    """
    assert h >= 2
    states: Set[str] = {"q_in", "q_acc"}
    trans: Dict[Tuple[str, str], List[Tuple[str, int]]] = {}

    def add(s: str, sym: str, ns: str, mv: int) -> None:
        assert mv in (0, +1), "1NFA cannot make left moves!"
        states.add(s)
        states.add(ns)
        trans.setdefault((s, sym), []).append((ns, mv))

    for p in range(h):
        add("q_in", LEFT_END, f"Bnd_{p}", +1)
        add(f"Bnd_{p}", RIGHT_END, "q_acc", 0)
        add(f"Bnd_{p}", "1", f"Hdr0_{p}", +1)
        start_blk = f"In0_{p}_0" if p == 0 else f"Pre0_{p}_0_0"
        add(f"Hdr0_{p}", "0", start_blk, +1)

        # Rows r = 0 .. p-1 before row p: (p, r, c)
        for r in range(p):
            for c in range(h):
                s0 = f"Pre0_{p}_{r}_{c}"
                s1 = f"Pre1_{p}_{r}_{c}"
                add(s0, "0", s1, +1)
                if c + 1 < h:
                    nxt = f"Pre0_{p}_{r}_{c+1}"
                elif r + 1 < p:
                    nxt = f"Pre0_{p}_{r+1}_0"
                else:
                    nxt = f"In0_{p}_0"
                add(s1, "0", nxt, +1)
                add(s1, "1", nxt, +1)

        # Inside row p: (p, c)
        for c in range(h):
            i0 = f"In0_{p}_{c}"
            i1 = f"In1_{p}_{c}"
            add(i0, "0", i1, +1)
            if c + 1 < h:
                add(i1, "0", f"In0_{p}_{c+1}", +1)
                add(i1, "1", f"In0_{p}_{c+1}", +1)
            # Pick q = c if bit == 1! Remaining pairs = (h - 1 - p)*h + (h - 1 - c)
            rem = (h - 1 - p) * h + (h - 1 - c)
            post_target = f"Bnd_{c}" if rem == 0 else f"Post0_{c}_{rem}"
            add(i1, "1", post_target, +1)

    for q in range(h):
        for rem in range(1, h * h):
            p0 = f"Post0_{q}_{rem}"
            p1 = f"Post1_{q}_{rem}"
            add(p0, "0", p1, +1)
            nxt = f"Bnd_{q}" if rem == 1 else f"Post0_{q}_{rem - 1}"
            add(p1, "0", nxt, +1)
            add(p1, "1", nxt, +1)

    expected_1nfa = 3 * (h ** 3) + (h ** 2) + 2
    assert len(states) == expected_1nfa, f"Expected {expected_1nfa}, got {len(states)}"
    return TwoWayNFA(states, "q_in", {"q_acc"}, trans)


def contract_binary_automaton_to_owl(
    h: int,
    bin_aut: TwoWayNFA,
    alphabet_relations: List[Tuple[str, FrozenSet[Tuple[int, int]]]],
    use_row_delimited: bool = True,
) -> TwoWayNFA:
    """
    Lemma 3.2 (Block-Boundary Automaton Contraction):
    Given ANY s-state 2NFA (or 2DFA) `bin_aut` over {0, 1}, constructs an equivalent
    2NFA (resp. 2DFA when `bin_aut` is deterministic!) over the relation alphabet with
    AT MOST 2*s + 2 states such that:
      rel_aut accepts R_1 ... R_l  <==>  bin_aut accepts Enc(R_1) ... Enc(R_l).
    """
    enc_fn = encode_relation_row_delimited if use_row_delimited else encode_relation_flat
    q_list = sorted(bin_aut.states)
    rel_states: Set[str] = {"__ACC__", "__REJ__"}
    for d in ("L", "R"):
        for q in q_list:
            rel_states.add(f"{d}:{q}")

    rel_acc: Set[str] = {"__ACC__"}
    for d in ("L", "R"):
        for q in bin_aut.accept_states:
            rel_acc.add(f"{d}:{q}")

    rel_trans: Dict[Tuple[str, str], List[Tuple[str, int]]] = {}

    # 1. Endmarker transitions (< and >)
    for d in ("L", "R"):
        for q in q_list:
            if q in bin_aut.accept_states:
                continue
            for nxt_q, mv in bin_aut.transitions.get((q, LEFT_END), []):
                if mv == 0:
                    rel_trans.setdefault((f"{d}:{q}", LEFT_END), []).append((f"L:{nxt_q}", 0))
                elif mv == +1:
                    rel_trans.setdefault((f"{d}:{q}", LEFT_END), []).append((f"L:{nxt_q}", +1))
            for nxt_q, mv in bin_aut.transitions.get((q, RIGHT_END), []):
                if mv == 0:
                    rel_trans.setdefault((f"{d}:{q}", RIGHT_END), []).append((f"R:{nxt_q}", 0))
                elif mv == -1:
                    rel_trans.setdefault((f"{d}:{q}", RIGHT_END), []).append((f"R:{nxt_q}", -1))

    # 2. Intra-block excursion contraction for each relation symbol R
    is_det = bin_aut.is_deterministic()
    for sym_name, R in alphabet_relations:
        blk = enc_fn(h, R)
        L_B = len(blk)
        for d, start_idx in (("L", 0), ("R", L_B - 1)):
            for q in q_list:
                if q in bin_aut.accept_states:
                    continue
                # BFS inside block `blk` starting from (q, start_idx)
                start_cfg = (q, start_idx)
                visited = {start_cfg}
                queue = deque([start_cfg])
                hit_acc = False
                exits_left: Set[str] = set()
                exits_right: Set[str] = set()

                while queue:
                    cur_q, idx = queue.popleft()
                    bit_sym = blk[idx]
                    for nq, mv in bin_aut.transitions.get((cur_q, bit_sym), []):
                        if nq in bin_aut.accept_states:
                            hit_acc = True
                            if is_det:
                                break
                            continue
                        n_idx = idx + mv
                        if n_idx < 0:
                            exits_left.add(nq)
                        elif n_idx >= L_B:
                            exits_right.add(nq)
                        else:
                            ncfg = (nq, n_idx)
                            if ncfg not in visited:
                                visited.add(ncfg)
                                queue.append(ncfg)
                    if is_det and hit_acc:
                        break

                outs: List[Tuple[str, int]] = []
                if hit_acc:
                    outs.append(("__ACC__", 0))
                if not (is_det and hit_acc):
                    for lq in sorted(exits_left):
                        outs.append((f"R:{lq}", -1))
                    for rq in sorted(exits_right):
                        outs.append((f"L:{rq}", +1))
                if is_det and not outs:
                    outs.append(("__REJ__", 0))
                if outs:
                    rel_trans[(f"{d}:{q}", sym_name)] = outs

    assert len(rel_states) == 2 * bin_aut.num_states() + 2
    if is_det:
        assert all(len(v) <= 1 for v in rel_trans.values()), "Determinism lost during contraction!"
    return TwoWayNFA(rel_states, f"L:{bin_aut.initial_state}", rel_acc, rel_trans)


class OwlCoinClock2PFA:
    """
    Theorem 1.2(a): Endmarker-Synchronized Coin-Clock 2PFA with EXACTLY h + 5 states:
      {q_start, p_0..p_{h-1}, q_to_right, q_abort, q_reset, q_acc, q_rej} -> wait:
      Identify q_start with q_reset on '<'!!
      Check! When q_reset reaches '<', it IS in the initial state ready to guess p in [h]!
      Let's count:
        1. q_reset (initial state on '<'): on '<' picks p in [h] uniformly (1/h) and moves +1;
           on any R in Sigma_h moves -1 deterministically!
        2. p_0 .. p_{h-1} (h path states):
           - on '>': transitions deterministically to q_acc (stay/halt).
           - on R: if N_R(p) != empty, picks p' in N_R(p) uniformly and moves +1;
                   if N_R(p) == empty, transitions deterministically to q_to_right (stay/+1).
        3. q_to_right: on R moves +1; on '>' transitions deterministically to q_abort (move -1?
           Or stay on '>' and toss first 1/(4h) coin so EVEN l=0 / all l>=1 cross l+1 coins!).
        4. q_abort: on '>' or R, with prob 1/(4h) stays in q_abort and moves -1;
           with prob 1 - 1/(4h) switches to q_reset and moves -1;
           on '<', transitions deterministically to q_rej (halt)!
        5. q_acc (accepting halting sink).
        6. q_rej (rejecting halting sink).
      TOTAL STATES = h + 5 (for h >= 2)!!
    """

    def __init__(self, h: int):
        assert h >= 2
        self.h = h
        self.state_names = (
            ["q_reset"]
            + [f"p_{i}" for i in range(h)]
            + ["q_to_right", "q_abort", "q_acc", "q_rej"]
        )
        assert len(self.state_names) == h + 5

    def exact_acceptance_probability(self, word: List[FrozenSet[Tuple[int, int]]]) -> Fraction:
        """
        Computes the EXACT rational acceptance probability on `word` by solving the
        exact transient Markov chain linear system (I - Q) u = r_acc over Q (via Fractions
        for small systems or exact Gaussian elimination).
        """
        h = self.h
        l_len = len(word)
        n_pos = l_len + 2  # 0 is '<', 1..l_len are R_1..R_l, l_len+1 is '>'
        alpha = Fraction(1, 4 * h)

        # Enumerate transient configurations (state, pos)
        cfgs: List[Tuple[str, int]] = []
        for s in self.state_names:
            if s in ("q_acc", "q_rej"):
                continue
            for pos in range(n_pos):
                cfgs.append((s, pos))
        idx_of = {c: idx for idx, c in enumerate(cfgs)}
        m = len(cfgs)

        # Build exact rational linear system (I - Q) u = rhs
        mat = [[Fraction(1 if i == j else 0) for j in range(m)] for i in range(m)]
        rhs = [Fraction(0) for _ in range(m)]

        def add_tr(src_idx: int, ns: str, npos: int, prob: Fraction) -> None:
            if ns == "q_acc":
                rhs[src_idx] += prob
            elif ns == "q_rej":
                pass
            else:
                mat[src_idx][idx_of[(ns, npos)]] -= prob

        for i_cfg, (st, pos) in enumerate(cfgs):
            if pos == 0:  # LEFT_END '<'
                if st == "q_reset":
                    for p in range(h):
                        add_tr(i_cfg, f"p_{p}", 1, Fraction(1, h))
                elif st == "q_abort":
                    add_tr(i_cfg, "q_rej", 0, Fraction(1, 1))
                else:
                    add_tr(i_cfg, "q_rej", 0, Fraction(1, 1))
            elif pos == l_len + 1:  # RIGHT_END '>'
                if st.startswith("p_"):
                    add_tr(i_cfg, "q_acc", pos, Fraction(1, 1))
                elif st == "q_to_right":
                    add_tr(i_cfg, "q_abort", pos, Fraction(1, 1))
                elif st == "q_abort":
                    add_tr(i_cfg, "q_abort", pos - 1, alpha)
                    add_tr(i_cfg, "q_reset", pos - 1, Fraction(1, 1) - alpha)
                elif st == "q_reset":
                    add_tr(i_cfg, "q_reset", pos - 1, Fraction(1, 1))
            else:  # Ordinary relation symbol R = word[pos - 1]
                R = word[pos - 1]
                if st.startswith("p_"):
                    p = int(st.split("_")[1])
                    nbrs = sorted(q for (a, q) in R if a == p)
                    if nbrs:
                        pr = Fraction(1, len(nbrs))
                        for q in nbrs:
                            add_tr(i_cfg, f"p_{q}", pos + 1, pr)
                    else:
                        add_tr(i_cfg, "q_to_right", pos + 1, Fraction(1, 1))
                elif st == "q_to_right":
                    add_tr(i_cfg, "q_to_right", pos + 1, Fraction(1, 1))
                elif st == "q_abort":
                    add_tr(i_cfg, "q_abort", pos - 1, alpha)
                    add_tr(i_cfg, "q_reset", pos - 1, Fraction(1, 1) - alpha)
                elif st == "q_reset":
                    add_tr(i_cfg, "q_reset", pos - 1, Fraction(1, 1))

        # Exact rational Gaussian elimination for u[idx_of[("q_reset", 0)]]
        for col in range(m):
            piv = None
            for row in range(col, m):
                if mat[row][col] != 0:
                    piv = row
                    break
            assert piv is not None, "Singular transient matrix (non-halting sink!)"
            mat[col], mat[piv] = mat[piv], mat[col]
            rhs[col], rhs[piv] = rhs[piv], rhs[col]
            pv = mat[col][col]
            for c2 in range(col, m):
                mat[col][c2] /= pv
            rhs[col] /= pv
            for row in range(m):
                if row != col and mat[row][col] != 0:
                    fac = mat[row][col]
                    for c2 in range(col, m):
                        mat[row][c2] -= fac * mat[col][c2]
                    rhs[row] -= fac * rhs[col]

        return rhs[idx_of[("q_reset", 0)]]
