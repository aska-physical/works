"""Exact N-1/N-2/N-3 line-outage screening with k x k Schur complements.

Notation: L = B diag(b) B^T is the susceptance Laplacian and
Pi = D^{1/2} B^T L^+ B D^{1/2} the orthogonal projector (rank n-1) onto the weighted
cut space.  For an outage set S, M_S = I - Pi_SS satisfies

    det M_S     = tau(G \\ S) / tau(G)          (weighted spanning-tree ratio)
    corank M_S  = components(G \\ S) - 1,

so M_S is singular exactly when S islands the grid.  Otherwise the surviving flows
are f + T[S]^T y with (I - T_SS)^T y = f_S, a k x k solve per outage set.
"""
from math import comb

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from . import _native
from ._native import as_sets, dbl, i64, ptr

ISLAND_TOL = 1e-10      # |det M_S| below this is an islanding outage; see screen().gap


def graph_components(grid, sets, threads=None):
    """Number of connected components after each outage set, by graph search."""
    s = as_sets(sets, grid.E)
    p, nbr, eid = grid.adjacency()
    out = np.empty(len(s), dtype=np.int32)
    native = _native.lib()
    if native is not None:
        native.gs_components(grid.n, grid.E, ptr(p), ptr(nbr), ptr(eid), s.shape[1],
                             i64(len(s)), ptr(s), ptr(out),
                             _native.threads(threads, len(s) * (grid.n + grid.E)))
        return out
    for q, outage in enumerate(s):
        out[q] = component_labels(grid, outage)[0]
    return out


def component_labels(grid, outage):
    """(count, label of each bus) after removing the lines in `outage`."""
    keep = np.ones(grid.E, dtype=bool)
    keep[np.asarray(outage, dtype=int)] = False
    graph = sp.coo_matrix((np.ones(keep.sum()), (grid.frm[keep], grid.to[keep])),
                          shape=(grid.n, grid.n))
    return sp.csgraph.connected_components(graph, directed=False)


def rebalance(pg, pl, labels, count):
    """Balance each island by scaling generation down or shedding load pro rata."""
    g = np.bincount(labels, pg, count)
    d = np.bincount(labels, pl, count)
    served = np.minimum(g, d)
    scale_g = np.divide(served, g, out=np.zeros(count), where=g > 0)
    scale_d = np.divide(served, d, out=np.zeros(count), where=d > 0)
    return pg * scale_g[labels], pl * scale_d[labels]


def pairs(E):
    i, j = np.triu_indices(E, 1)
    return np.column_stack([i, j]).astype(np.int32)


def unrank_triples(E, index):
    """Outage triples (i < j < k) at the given positions of the lexicographic order."""
    index = np.asarray(index, dtype=np.int64)
    before = np.array([comb(E, 3) - comb(E - i, 3) for i in range(E + 1)], dtype=np.int64)
    i = np.searchsorted(before, index, side="right") - 1
    rest, m = index - before[i], E - i - 1
    # Largest j0 with j0*m - j0*(j0+1)/2 <= rest, corrected for float rounding.
    j0 = np.floor(((2 * m - 1) - np.sqrt((2.0 * m - 1) ** 2 - 8.0 * rest)) / 2).astype(np.int64)
    start = lambda q: q * m - q * (q + 1) // 2
    j0 = np.where(start(j0 + 1) <= rest, j0 + 1, j0)
    j0 = np.where(start(j0) > rest, j0 - 1, j0)
    j = i + 1 + j0
    return np.column_stack([i, j, j + 1 + rest - start(j0)]).astype(np.int32)


class Screen:
    """Result of an exhaustive screen.

    sev: worst surviving loading (fraction of rating) per outage set in lexicographic
    order, -1 where the set islands the grid.
    gap: (largest evaluated |det| classed as islanding, smallest |det| classed as connected).
    """

    def __init__(self, k, E, sev, gap):
        self.k, self.E, self.sev, self.gap = k, E, sev, gap

    @property
    def islanding(self):
        return self.sev < 0

    def sets(self, index):
        if self.k == 1:
            return np.asarray(index, dtype=np.int32)[:, None]
        if self.k == 2:
            return pairs(self.E)[index]
        return unrank_triples(self.E, index)


class OutageEngine:
    """Pre-factored outage engine for one grid and one operating point."""

    def __init__(self, grid):
        self.grid = grid
        n, E = grid.n, grid.E
        lap = grid.laplacian()[1:, 1:]                    # bus 0 grounded
        x = np.linalg.inv(lap)
        # One Newton step with an extended-precision residual, evaluated sparsely:
        # it removes the condition-number loss from every later quantity.
        lap_ld = sp.csr_matrix(lap)
        x_ld = x.astype(np.longdouble)
        resid = np.eye(n - 1, dtype=np.longdouble)
        for r in range(n - 1):
            at = slice(lap_ld.indptr[r], lap_ld.indptr[r + 1])
            # row r of the exact Laplacian; its diagonal is re-summed in long double
            cols, vals = lap_ld.indices[at], lap_ld.data[at].astype(np.longdouble)
            touching = (grid.frm == r + 1) | (grid.to == r + 1)
            vals[cols == r] = grid.b[touching].astype(np.longdouble).sum()
            resid[r] -= vals @ x_ld[cols]
        x_ld = x_ld + (x @ resid.astype(float)).astype(np.longdouble)
        full = np.zeros((n, n), dtype=np.longdouble)
        full[1:, 1:] = x_ld
        diff = full[grid.frm] - full[grid.to]             # B^T X
        transfer = diff[:, grid.frm] - diff[:, grid.to]   # B^T X B
        b = grid.b.astype(np.longdouble)
        root = np.sqrt(b)
        self.theta = np.asarray(full @ grid.p.astype(np.longdouble), dtype=float)
        self.theta -= self.theta.mean()
        self.f = np.asarray(b * (diff @ grid.p.astype(np.longdouble)), dtype=float)
        self.T = np.ascontiguousarray(transfer * b[None, :], dtype=float)  # T[s, e]
        self.Pi = np.asarray(root[:, None] * transfer * root[None, :], dtype=float)
        self.ginv = np.asarray(full, dtype=float)
        self.incap = np.ascontiguousarray(1.0 / grid.cap)
        self.bridge = 1.0 - np.diag(self.Pi) < ISLAND_TOL

    # -- batched exact flows -------------------------------------------------

    def flows(self, sets, want_flows=True, threads=None):
        """(flows, worst loading, det M_S) for a list of same-size outage sets, k <= 3.

        Islanding sets get NaN flows and loading -1; use `islanded_flows` for those.
        """
        s = as_sets(sets, self.grid.E)
        m, k = s.shape
        if not 1 <= k <= 3:
            raise ValueError("flows() handles 1, 2 or 3 simultaneous outages")
        if k > 1 and np.any(np.diff(np.sort(s, axis=1), axis=1) == 0):
            raise ValueError("flows() requires distinct lines within each outage set")
        native = _native.lib()
        if native is None:
            return self._flows_numpy(s, want_flows)
        out = np.empty((m, self.grid.E)) if want_flows else None
        sev, det = np.empty(m), np.empty(m)
        native.gs_flows(self.grid.E, k, i64(m), ptr(s), ptr(self.T), ptr(self.f),
                        ptr(self.incap), dbl(ISLAND_TOL), ptr(out), ptr(sev), ptr(det),
                        _native.threads(threads, m * self.grid.E))
        return out, sev, det

    def _flows_numpy(self, s, want_flows=True, chunk=4096):
        m, k = s.shape
        E = self.grid.E
        out = np.empty((m, E)) if want_flows else None
        sev, det = np.empty(m), np.empty(m)
        for lo in range(0, m, chunk):
            q = s[lo:lo + chunk]
            a = np.eye(k)[None] - self.T[q[:, :, None], q[:, None, :]].transpose(0, 2, 1)
            d = np.linalg.det(a)
            isl = np.abs(d) < ISLAND_TOL
            a[isl] = np.eye(k)
            y = np.linalg.solve(a, self.f[q][:, :, None])[:, :, 0]
            r = self.f + np.einsum("ma,mae->me", y, self.T[q])
            np.put_along_axis(r, q.astype(np.int64), 0.0, axis=1)
            v = (np.abs(r) * self.incap).max(axis=1)
            v[isl], r[isl] = -1.0, np.nan
            sev[lo:lo + chunk], det[lo:lo + chunk] = v, d
            if want_flows:
                out[lo:lo + chunk] = r
        return out, sev, det

    # -- exhaustive screens --------------------------------------------------

    def screen(self, k, threads=None):
        """Worst surviving loading for every k-line outage, k = 1, 2, 3."""
        if k not in (1, 2, 3):
            raise ValueError("k must be 1, 2 or 3")
        E = self.grid.E
        native = _native.lib()
        if k == 1:
            _, sev, det = self.flows(np.arange(E)[:, None], want_flows=False, threads=threads)
        elif native is None:
            if k == 3 and comb(E, 3) > 2_000_000:
                raise RuntimeError("exhaustive N-3 at this size needs a C compiler")
            index = pairs(E) if k == 2 else unrank_triples(E, np.arange(comb(E, 3)))
            _, sev, det = self._flows_numpy(index, want_flows=False)
        else:
            sev, gap = np.empty(comb(E, k), dtype=np.float32), np.empty(2)
            call = native.gs_screen2 if k == 2 else native.gs_screen3
            call(E, ptr(self.T), ptr(self.f), ptr(self.incap), dbl(ISLAND_TOL),
                 ptr(sev), ptr(gap), _native.threads(threads, sev.size * E))
            return Screen(k, E, sev, tuple(gap.tolist()))
        isl = sev < 0
        gap = (float(np.abs(det[isl]).max(initial=0.0)),
               float(np.abs(det[~isl]).min(initial=np.inf)))
        return Screen(k, E, sev, gap)

    def audit_triples(self, screen, threads=None):
        """Check the islanding flag of every triple against graph search.

        Uses the bridges of the grid with each pair removed, so it is exact and does
        not touch floating point.  Returns (triples, islanding triples, mismatches).
        """
        E = self.grid.E
        if (screen.k != 3 or screen.E != E or screen.sev.shape != (comb(E, 3),)
                or screen.sev.dtype != np.float32):
            raise ValueError("audit_triples requires a complete N-3 screen for this grid size")
        native = _native.lib()
        if native is None:
            raise RuntimeError("audit_triples needs a C compiler")
        p, nbr, eid = self.grid.adjacency()
        res = np.zeros(3, dtype=np.int64)
        native.gs_audit3(self.grid.n, self.grid.E, ptr(p), ptr(nbr), ptr(eid),
                         ptr(screen.sev), ptr(res), _native.threads(threads))
        return tuple(int(v) for v in res)

    def islanded_flows(self, outage):
        """Flows after an outage that may island the grid, any k.

        Each island is rebalanced first.  M_S z = g_S is then singular but
        consistent, and its null space only shifts whole islands, so the
        least-squares solution gives the exact flow on every surviving line.
        Returns (flows, islands, demand served).
        """
        s = np.asarray(outage, dtype=int)
        g = self.grid
        count, labels = component_labels(g, s)
        pg, pl = rebalance(g.pg, g.pl, labels, count) if count > 1 else (g.pg, g.pl)
        theta = self.ginv @ (pg - pl)
        root = np.sqrt(g.b)
        scaled = root * (theta[g.frm] - theta[g.to])
        m = np.eye(s.size) - self.Pi[np.ix_(s, s)]
        z = np.linalg.lstsq(m, scaled[s], rcond=1e-9)[0]
        f = root * (scaled + self.Pi[:, s] @ z)
        f[s] = 0.0
        return f, count, float(pl.sum())


# -- reference solvers -------------------------------------------------------

def spsolve_flows(grid, outage, refine=False):
    """Post-outage flows by building and refactoring the sparse grounded Laplacian.

    With refine=True two steps of iterative refinement (long double residual) are
    applied, which separates the error of the reference from that of the engine.
    """
    keep = np.ones(grid.E, dtype=bool)
    keep[np.asarray(outage, dtype=int)] = False
    i, j, b = grid.frm[keep], grid.to[keep], grid.b[keep]
    lap = sp.csc_matrix((np.concatenate([b, b, -b, -b]),
                         (np.concatenate([i, j, i, j]), np.concatenate([i, j, j, i]))),
                        shape=(grid.n, grid.n))[1:, 1:]
    theta = np.zeros(grid.n)
    theta[1:] = spla.spsolve(lap, grid.p[1:])
    flow = np.zeros(grid.E)
    if refine:
        fine = theta.astype(np.longdouble)
        bl = b.astype(np.longdouble)
        for _ in range(2):
            fl = bl * (fine[i] - fine[j])
            r = grid.p.astype(np.longdouble)
            np.subtract.at(r, i, fl)
            np.add.at(r, j, fl)
            fine[1:] += spla.spsolve(lap, r[1:].astype(float))
        flow[keep] = (bl * (fine[i] - fine[j])).astype(float)
    else:
        flow[keep] = b * (theta[i] - theta[j])
    return flow


def dense_flows(grid, outage):
    """Post-outage flows by dense O(n^3) refactorization."""
    keep = np.ones(grid.E, dtype=bool)
    keep[np.asarray(outage, dtype=int)] = False
    theta = np.zeros(grid.n)
    theta[1:] = np.linalg.solve(grid.laplacian(keep)[1:, 1:], grid.p[1:])
    return np.where(keep, grid.b * (theta[grid.frm] - theta[grid.to]), 0.0)
