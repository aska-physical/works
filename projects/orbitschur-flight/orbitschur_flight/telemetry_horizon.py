# SPDX-License-Identifier: Apache-2.0
"""Exact finite-bit memory horizons for delayed safe-mode and recovery logic.

A recovery controller is a finite automaton Q driven by complete events (commands, fault
flags, clock ticks). Its implementation splits memory into

  protected symbol  c in {0..K-1}, hardened or confirmed by downlink, and
  workspace         w in {0..L}^m, scrubbed so that differences shrink by q per tick.

After H ticks with d_0 = L, d_{j+1} = floor(q d_j), d_H = 0, the workspace no longer
remembers its start. H models a light-time window in which only the protected symbols
persist. This module computes how small K can be.

Everything uses int and Fraction. There are no floats, no float division and no math-library
calls beyond integer gcd. Mathematical research prototype on synthetic scenarios.
NOT flight-certified avionics.
"""
from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import gcd

LIGHT_SPEED_M_PER_S = 299792458


def ceil_div(a: int, b: int) -> int:
    return -(-a // b)


def bits_for(symbols: int) -> int:
    """Bits needed to store one of ``symbols`` values."""
    if symbols < 1:
        raise ValueError("need at least one symbol")
    return (symbols - 1).bit_length()


def root_ceil(value: int, power: int) -> int:
    """Smallest K with K**power >= value."""
    k = 1
    while k ** power < value:
        k += 1
    return k


def light_time_steps(distance_m: int, tick_s) -> int:
    """One-way light time in whole controller ticks, rounded up."""
    tick = Fraction(tick_s)
    if distance_m < 0 or tick <= 0:
        raise ValueError("need a nonnegative distance and a positive tick")
    ticks = Fraction(distance_m, LIGHT_SPEED_M_PER_S) * Fraction(tick.denominator, tick.numerator)
    return ceil_div(ticks.numerator, ticks.denominator)


def forgetting_sequence(span: int, q) -> list[int]:
    """d_0 = span, d_{j+1} = floor(q d_j), down to 0. The horizon H is len - 1."""
    q = Fraction(q)
    if span < 1 or not 0 < q < 1:
        raise ValueError("need span >= 1 and 0 < q < 1")
    out = [span]
    while out[-1]:
        out.append(q.numerator * out[-1] // q.denominator)
    return out


# ---------------------------------------------------------------- automata

def check_table(delta) -> int:
    """delta[a][s] is the successor of state s on letter a. Returns |Q|."""
    if not delta or not delta[0]:
        raise ValueError("need at least one letter and one state")
    n = len(delta[0])
    if any(len(row) != n or any(not 0 <= t < n for t in row) for row in delta):
        raise ValueError("transition table must be total and closed")
    return n


def _relabel(keys) -> list[int]:
    names: dict = {}
    return [names.setdefault(k, len(names)) for k in keys]


def minimize(delta, outputs, start: int = 0):
    """Reachable minimal automaton by partition refinement. Returns (delta, outputs)."""
    n = check_table(delta)
    if len(outputs) != n or not 0 <= start < n:
        raise ValueError("need one output per state and a valid start")
    seen, stack = [start], [start]
    while stack:
        s = stack.pop()
        for row in delta:
            if row[s] not in seen:
                seen.append(row[s])
                stack.append(row[s])
    classes = dict(zip(seen, _relabel(outputs[s] for s in seen)))
    while True:
        new = dict(zip(seen, _relabel((classes[s], *(classes[row[s]] for row in delta))
                                      for s in seen)))
        if len(set(new.values())) == len(set(classes.values())):
            break
        classes = new
    count = len(set(classes.values()))
    pick = {c: s for s, c in reversed(list(classes.items()))}
    return ([[classes[row[pick[c]]] for c in range(count)] for row in delta],
            [outputs[pick[c]] for c in range(count)])


def merge_partition(delta, h: int) -> list[int]:
    """Classes of E_h, where s E_h t iff every length-h word sends s and t together."""
    n = check_table(delta)
    if h < 0:
        raise ValueError("horizon must be nonnegative")
    labels = list(range(n))
    for _ in range(h):
        new = _relabel(tuple(labels[row[s]] for row in delta) for s in range(n))
        if new == labels:
            break
        labels = new
    return labels


def autonomous_minimum(delta, h: int) -> int:
    """|Q / E_H|: exact protected states when the protected part ignores the workspace."""
    return len(set(merge_partition(delta, h)))


def largest_image(delta, h: int) -> int:
    """max |T_u(Q)| over all words u of length h, by exact subset propagation."""
    level = {frozenset(range(check_table(delta)))}
    for _ in range(h):
        level = {frozenset(row[s] for s in part) for part in level for row in delta}
    return max(map(len, level))


def capacity_minimum(delta, h: int) -> int:
    """Smallest K with K^(h+1) >= max |T_u(Q)|. Necessary with feedback, not sufficient."""
    return root_ceil(largest_image(delta, h), h + 1)


def window_collisions(step, emit, h: int) -> int:
    """Overlapping-window consistency of a proposed protected code.

    step[a][s] is the full controller transition (any schedule phase included) and emit[s]
    the protected symbol. Returns the number of distinct state pairs that can still agree
    after sharing h events and h + 1 symbols. Zero means every window determines the state,
    so a workspace holding the last h (symbol, event) pairs suffices to run the controller.
    """
    n = check_table(step)
    if len(emit) != n:
        raise ValueError("need one symbol per state")
    fibers: dict[int, list[int]] = {}
    for s in range(n):
        fibers.setdefault(emit[s], []).append(s)
    pairs = {(s, t) for f in fibers.values() for i, s in enumerate(f) for t in f[i + 1:]}
    for _ in range(h):
        nxt = set()
        for row in step:
            for s, t in pairs:
                x, y = row[s], row[t]
                if x != y and emit[x] == emit[y]:
                    nxt.add((x, y) if x < y else (y, x))
        pairs = nxt
        if not pairs:
            break
    return len(pairs)


# ---------------------------------------------------------------- idle events

def necklace_count(k: int, length: int) -> int:
    """N_K(l) = (1/l) sum_j K^gcd(l, j), the number of rotation classes of K-ary words."""
    if k < 1 or length < 1:
        raise ValueError("need positive arguments")
    total = sum(k ** gcd(length, j) for j in range(length))
    if total % length:
        raise ArithmeticError("Burnside sum must be divisible")
    return total // length


# Integer approximations of 1000 sin(2 pi j / 9). They only propose a cut. The
# certificate below is checked combinatorially and does not rely on them.
_CUT_WEIGHTS_9 = (0, 643, 985, 866, 342, -342, -866, -985, -643)


def idle_capacity_certificate(weights=_CUT_WEIGHTS_9) -> dict:
    """Prove that at most N_2(l) states survive idling in binary windows of length l.

    While the controller idles, windows follow the binary de Bruijn graph and distinct
    states need vertex-disjoint cycles. The rotation classes give N_2(l) disjoint cycles.
    A set of N_2(l) words that meets every cycle gives the matching upper bound. That set
    is verified by peeling: once it is removed, every remaining word dies out.
    """
    length = len(weights)
    words = set(product((0, 1), repeat=length))

    def orbit(w):
        return {w[j:] + w[:j] for j in range(length)}

    def score(w):
        return sum(a * b for a, b in zip(w, weights))

    classes = {min(orbit(w)) for w in words}
    cut = {w for w in words if score(w) >= 0 > score(w[-1:] + w[:-1])
           or (w in classes and all(score(v) == 0 for v in orbit(w)))}
    live, rounds = words - cut, 0
    while live:
        nxt = {w for w in live if any(w[1:] + (b,) in live for b in (0, 1))}
        if len(nxt) == len(live):
            raise ValueError("the proposed cut misses a cycle")
        live, rounds = nxt, rounds + 1
    return {"length": length, "disjoint_cycles": len(classes), "cut_size": len(cut),
            "peeling_rounds": rounds, "windows": len(words)}


def idle_minimum(states: int, h: int) -> int:
    """Smallest K allowed by the necklace bound when some event leaves every state fixed."""
    k = 1
    while necklace_count(k, h + 1) < states:
        k += 1
    return k


# ---------------------------------------------------------------- symmetry recovery tables

def dihedral_table(m: int):
    """Right multiplication on the dihedral group of order 2m. State a + m b is r^a s^b."""
    def mul(x, y):
        a, b, u, v = x % m, x // m, y % m, y // m
        return (a - u if b else a + u) % m + m * (b ^ v)
    return [[mul(s, g) for s in range(2 * m)] for g in range(2 * m)]


def cyclic_table(m: int):
    return [[(s + g) % m for s in range(m)] for g in range(m)]


def scheduled_code(delta, schedule):
    """Extend a controller by a cyclic schedule of emissions.

    ``schedule`` lists functions state -> symbol. Returns (step, emit) on states
    phase * |Q| + s, the inputs ``window_collisions`` expects.
    """
    n, p = check_table(delta), len(schedule)
    step = [[(phase + 1) % p * n + row[s] for phase in range(p) for s in range(n)]
            for row in delta]
    return step, [f(s) for f in schedule for s in range(n)]


def dihedral_marker_schedule(log2_m: int):
    """Three-symbol code: marker 2, the reflection bit, then the rotation bits."""
    m = 1 << log2_m
    return [lambda s: 2, lambda s: s // m] + [
        (lambda s, i=i: (s % m >> i) & 1) for i in range(log2_m)]


def dihedral4_binary_schedule():
    """Two-symbol self-synchronising code for the dihedral group of order 8."""
    return [lambda s: 0, lambda s: 0, lambda s: 1, lambda s: s // 4, lambda s: 1,
            lambda s: s % 4 & 1, lambda s: s % 4 >> 1, lambda s: 0]


def cyclic16_binary_schedule():
    """Two-symbol self-synchronising code for the cyclic group of order 16."""
    return [lambda s: 0, lambda s: 0, lambda s: 1, lambda s: s & 1, lambda s: 1,
            lambda s: s >> 1 & 1, lambda s: s >> 2 & 1, lambda s: s >> 3]


# ---------------------------------------------------------------- delay line with parity

def delay_table(n: int):
    """n-tick bit delay plus running parity. Letters (u, a) flip parity by u, insert a.

    State bits 0..n-1 hold the delay line newest first, bit n the parity.
    """
    mask = (1 << n) - 1
    return [[((s << 1 | a) & mask) | ((s >> n ^ u) << n) for s in range(2 << n)]
            for u in (0, 1) for a in (0, 1)]


def delay_image(n: int, h: int) -> int:
    """|T_u(Q)| for every length-h word, from the F_2 rank of the linear part.

    The update is affine with one linear part for all letters, so every image has size
    2^rank(A^h). That number is also |Q / E_h|.
    """
    rows = []  # images of basis states under the linear part, as bit masks
    for j in range(n + 1):
        s = 1 << j
        for _ in range(h):
            s = ((s << 1) & ((1 << n) - 1)) | (s >> n) << n
        rows.append(s)
    rank = 0
    while rows:
        pivot = rows.pop()
        if pivot:
            rank += 1
            low = pivot & -pivot
            rows = [r ^ pivot if r & low else r for r in rows]
    return 1 << rank


def protected_bits(n: int, h: int) -> int:
    """Exact minimum number of protected bits with feedback for delay n >= 1 plus parity."""
    if n < 1 or h < 1:
        raise ValueError("need n >= 1 and h >= 1")
    return ceil_div(1 + max(n - h, 0), h + 1)


def largest_delay(k: int, h: int) -> int:
    """Largest delay that k >= 1 protected bits can carry. The wall is one tick later."""
    return k * (h + 1) + h - 1


_WEIGHTS = {4: (1, 3, 9, 27), 8: (1, 2, 5, 10, 22, 44, 92, 184)}  # oldest tap first


class PackedDelay:
    """Delay-plus-parity controller with the minimum number of protected bits at H = 8.

    Taps live in 8-bit words that halve every surviving difference per tick. A segment of
    up to four taps uses one word, up to eight uses two.
    """

    H = 8

    def __init__(self, n: int):
        self.n, self.k = n, protected_bits(n, self.H)
        rest = n - (self.H + 1) * (self.k - 1)
        self.lengths = [self.H] * (self.k - 1) + [min(self.H, rest)]
        if rest > self.H:
            self.lengths.append(rest - self.H)
        self.layout = [(_WEIGHTS[4][:r], 1) if r <= 4 else (_WEIGHTS[8][:r], 2)
                       for r in self.lengths]
        self.words = sum(w for _, w in self.layout)
        self.raw_bits = self.k + 8 * self.words
        self.digital_bits = n + 1
        self._decode = [{self._pack(j, bits): bits for bits in product((0, 1), repeat=r)}
                        for j, r in enumerate(self.lengths)]
        if any(len(t) != 1 << r for t, r in zip(self._decode, self.lengths)):
            raise ArithmeticError("packing is not injective")

    def _pack(self, j, newest_first):
        weights, width = self.layout[j]
        z = newest_first[::-1]
        return tuple(sum(weights[i] * z[i] for i in range(o, len(z), width))
                     for o in range(width))

    def encode(self, line, parity):
        """line is a bit tuple, newest first. Returns (protected bits, packed words)."""
        core, taps, rest = [], [], tuple(line)
        for j, r in enumerate(self.lengths):
            seg, rest = rest[:r], rest[r:]
            if j == self.k:
                seg = tuple(v ^ parity for v in seg)
            taps.append(seg)
            if j < self.k - 1:
                core.append(rest[0])
                rest = rest[1:]
            elif j == self.k - 1:
                core.append(parity ^ seg[-1])
        return tuple(core), tuple(self._pack(j, s) for j, s in enumerate(taps))

    def output(self, core, words) -> int:
        """Current answer: parity XOR the oldest bit of the line."""
        taps = [self._decode[j][w] for j, w in enumerate(words)]
        return taps[-1][-1] if len(taps) > self.k else core[-1]

    def tick(self, core, words, u: int, a: int):
        """One event. New words depend on the old core and on taps of the same segment."""
        taps = [self._decode[j][w] for j, w in enumerate(words)]
        entering = (a,) + core[:-1] + (core[-1] ^ u,)
        new = []
        for j, seg in enumerate(taps):
            kept = tuple(v ^ u for v in seg[:-1]) if j == self.k else seg[:-1]
            new.append((entering[j],) + kept)
        parity = core[-1] ^ taps[self.k - 1][-1]
        fresh = tuple(seg[-1] for seg in taps[:self.k - 1])
        fresh += (parity ^ u ^ new[self.k - 1][-1],)
        return fresh, tuple(self._pack(j, s) for j, s in enumerate(new))

    def contraction_holds(self) -> bool:
        """Every same-core difference at least halves, in the maximum norm.

        Equal cores and equal events inject equal bits, so a difference is a vector in
        {-1, 0, 1}^r that shifts by one tap and may flip sign. Checking all of them covers
        every reachable pair.
        """
        for j, r in enumerate(self.lengths):
            for z in product((-1, 0, 1), repeat=r):  # newest first
                before = max(map(abs, self._pack(j, z)))
                after = max(map(abs, self._pack(j, (0,) + z[:-1])))
                if 2 * after > before:
                    return False
            if max(self._pack(j, (1,) * r)) > 254:
                return False
        return True


def safe_mode_controller():
    """Small timed recovery example without an idle event.

    States: nominal, safe hold, detumble, sun acquisition, isolate A, isolate B.
    Letters: tick (advance the recovery sequence), fault A, fault B.
    """
    names = ("nominal", "safe_hold", "detumble", "sun_acquisition", "isolate_a", "isolate_b")
    tick = [0, 2, 3, 0, 1, 1]
    fault_a = [4, 4, 1, 1, 4, 4]
    fault_b = [5, 5, 1, 1, 5, 5]
    return names, [tick, fault_a, fault_b]
