"""Deterministic DC cascade simulation on top of the outage engine.

Model: after the initial outage each island is balanced (generation scaled down, or
load shed pro rata), the DC flow is solved, every line loaded above `trip` times its
rating opens, and the process repeats until nothing trips.  It has no relay timing,
operator action, voltage or frequency dynamics.
"""
from dataclasses import dataclass

import numpy as np

from . import _native
from ._native import as_sets, dbl, i64, ptr
from .contingency import component_labels, rebalance

TRIP = 1.2      # emergency rating as a multiple of the normal rating


@dataclass
class CascadeResult:
    shed: np.ndarray        # fraction of demand not served at the end
    tripped: np.ndarray     # lines tripped by overload (initial outage excluded)
    rounds: np.ndarray
    islands: np.ndarray     # islands at the end
    loading: np.ndarray     # worst loading right after the initial outage
    flows: np.ndarray = None


def _minimum_degree(grid):
    nbr = [set() for _ in range(grid.n)]
    for a, c in zip(grid.frm.tolist(), grid.to.tolist()):
        nbr[a].add(c)
        nbr[c].add(a)
    left, order = set(range(grid.n)), []
    while left:
        v = min(left, key=lambda u: (len(nbr[u]), u))
        left.remove(v)
        order.append(v)
        for u in nbr[v]:
            nbr[u] |= nbr[v]
            nbr[u] -= {u, v}
    return np.array(order)


class Refactorizer:
    """Compiled sparse LDL^T refactorization with the symbolic analysis done once."""

    def __init__(self, grid):
        if _native.lib() is None:
            raise RuntimeError("the compiled refactorizer needs a C compiler")
        self.grid = grid
        n = grid.n
        order = _minimum_degree(grid)
        rank = np.empty(n, dtype=np.int32)
        rank[order] = np.arange(n)
        self.order = order
        a, c = rank[grid.frm], rank[grid.to]
        hi, lo = np.maximum(a, c), np.minimum(a, c)
        key, epos = np.unique(hi.astype(np.int64) * n + lo, return_inverse=True)
        col, row = key // n, key % n
        ap = np.concatenate([[0], np.cumsum(np.bincount(col, minlength=n))])
        parent, count, flag = np.full(n, -1), np.zeros(n, dtype=int), np.full(n, -1)
        for k in range(n):                       # elimination tree and column counts
            flag[k] = k
            for i in row[ap[k]:ap[k + 1]]:
                while flag[i] != k:
                    if parent[i] < 0:
                        parent[i] = k
                    count[i] += 1
                    flag[i] = k
                    i = parent[i]
        i32 = lambda v: np.ascontiguousarray(v, dtype=np.int32)
        self.fill = int(count.sum())
        self._idx = [i32(a), i32(c), np.ascontiguousarray(grid.b), i32(ap), i32(row),
                     i32(epos), i32(parent), i32(np.concatenate([[0], np.cumsum(count)]))]
        ends, other = np.concatenate([a, c]), np.concatenate([c, a])
        line = np.concatenate([np.arange(grid.E)] * 2)
        by = np.argsort(ends, kind="stable")
        self._adj = [i32(np.concatenate([[0], np.cumsum(np.bincount(ends, minlength=n))])),
                     i32(other[by]), i32(line[by])]
        self._pg = np.ascontiguousarray(grid.pg[order])
        self._pl = np.ascontiguousarray(grid.pl[order])
        self._incap = np.ascontiguousarray(1.0 / grid.cap)

    def run(self, sets, trip=TRIP, max_rounds=10_000, want_flows=False, threads=None):
        """Run up to max_rounds, with optional flows from the first round."""
        if not 1 <= max_rounds <= np.iinfo(np.intc).max:
            raise ValueError("max_rounds must be positive and fit a C int")
        s = as_sets(sets, self.grid.E)
        m, k = s.shape
        shed, load = np.empty(m), np.empty(m)
        tripped, rounds, islands = (np.empty(m, dtype=np.int32) for _ in range(3))
        flows = np.empty((m, self.grid.E)) if want_flows else None
        _native.lib().gs_cascade(
            self.grid.n, self.grid.E, *(ptr(v) for v in self._idx + self._adj),
            ptr(self._pg), ptr(self._pl), ptr(self._incap), dbl(trip), max_rounds,
            k, i64(m), ptr(s), ptr(shed), ptr(tripped), ptr(rounds), ptr(islands),
            ptr(load), ptr(flows), _native.threads(threads, 20 * m * self.grid.E))
        return CascadeResult(shed, tripped, rounds, islands, load, flows)

    def screen_once(self, sets, threads=None):
        """One refactorization per outage set and no tripping: the compiled baseline."""
        return self.run(sets, trip=np.inf, max_rounds=1, threads=threads)


def cascade_reference(grid, outage, trip=TRIP):
    """Plain NumPy cascade for one outage set, used to check the compiled one."""
    off = np.zeros(grid.E, dtype=bool)
    off[np.asarray(outage, dtype=int)] = True
    pg, pl, trips = grid.pg, grid.pl, 0
    while True:
        count, labels = component_labels(grid, np.flatnonzero(off))
        if count > 1:
            pg, pl = rebalance(pg, pl, labels, count)
        lap = grid.laplacian(~off)
        roots = np.unique(labels, return_index=True)[1]
        lap[roots, roots] += 1.0
        theta = np.linalg.solve(lap, pg - pl)
        f = np.where(off, 0.0, grid.b * (theta[grid.frm] - theta[grid.to]))
        over = np.abs(f) > trip * grid.cap
        if not over.any():
            return 1.0 - pl.sum() / grid.pl.sum(), trips, count
        trips += int(over.sum())
        off |= over
