"""Transmission-grid testbeds: IEEE 14/30/57/118 and a synthetic 500-bus grid.

All quantities are per unit on 100 MVA.  A DC model is used throughout: branch
susceptance is 1/(x * tap), and resistance, shunts and reactive power are ignored.
"""
from dataclasses import dataclass, field, replace

import numpy as np

from . import ieee_data

BASE_MVA = 100.0
IEEE_CASES = (14, 30, 57, 118)


@dataclass(frozen=True)
class Grid:
    name: str
    frm: np.ndarray          # from-bus index of each line
    to: np.ndarray           # to-bus index of each line
    b: np.ndarray            # line susceptance
    cap: np.ndarray          # thermal limit
    pg: np.ndarray           # generation at each bus
    pl: np.ndarray           # demand at each bus
    pmax: np.ndarray         # generation capacity at each bus
    renewable: np.ndarray    # weather-driven generation at each bus (0 for IEEE cases)
    xy: np.ndarray = None    # bus coordinates in miles, synthetic grid only
    region: np.ndarray = None
    notes: dict = field(default_factory=dict)

    @property
    def n(self):
        return self.pg.size

    @property
    def E(self):
        return self.b.size

    @property
    def p(self):
        """Net injection; sums to zero."""
        return self.pg - self.pl

    def incidence(self):
        """Dense bus-by-line incidence matrix, +1 at the from bus, -1 at the to bus."""
        inc = np.zeros((self.n, self.E))
        inc[self.frm, np.arange(self.E)] = 1.0
        inc[self.to, np.arange(self.E)] = -1.0
        return inc

    def laplacian(self, active=None):
        w = self.b if active is None else np.where(active, self.b, 0.0)
        lap = np.zeros((self.n, self.n))
        np.add.at(lap, (self.frm, self.to), -w)
        np.add.at(lap, (self.to, self.frm), -w)
        np.add.at(lap, (self.frm, self.frm), w)
        np.add.at(lap, (self.to, self.to), w)
        return lap

    def adjacency(self):
        """CSR-style (ptr, neighbour, line) arrays listing every line from both ends."""
        ends = np.concatenate([self.frm, self.to])
        other = np.concatenate([self.to, self.frm])
        line = np.concatenate([np.arange(self.E)] * 2)
        order = np.argsort(ends, kind="stable")
        ptr = np.concatenate([[0], np.cumsum(np.bincount(ends, minlength=self.n))])
        return tuple(np.ascontiguousarray(a, dtype=np.int32)
                     for a in (ptr, other[order], line[order]))

    def degree(self):
        return np.bincount(np.concatenate([self.frm, self.to]), minlength=self.n)


def ieee(nbus):
    """IEEE 14, 30, 57 or 118-bus system.

    Every generator runs at the same fraction of its capacity, chosen so that
    generation equals demand (the PGLib operating point, which is Pmax/2 for every
    unit, rescaled to remove its power imbalance).
    """
    if nbus not in IEEE_CASES:
        raise ValueError(f"no IEEE {nbus}-bus case; choose from {IEEE_CASES}")
    branch = np.array(getattr(ieee_data, f"BRANCH_{nbus}"), dtype=float)
    pl, pmax = np.zeros(nbus), np.zeros(nbus)
    for bus, mw in getattr(ieee_data, f"LOAD_{nbus}").items():
        pl[bus - 1] = mw / BASE_MVA
    for bus, mw in getattr(ieee_data, f"GEN_{nbus}").items():
        pmax[bus - 1] = mw / BASE_MVA
    level = pl.sum() / pmax.sum()
    return Grid(
        name=f"IEEE-{nbus}",
        frm=branch[:, 0].astype(np.int32) - 1, to=branch[:, 1].astype(np.int32) - 1,
        b=1.0 / (branch[:, 2] * branch[:, 3]), cap=branch[:, 4] / BASE_MVA,
        pg=pmax * level, pl=pl, pmax=pmax, renewable=np.zeros(nbus),
        notes={"dispatch_level": float(level)})


# Conductor-class ratings [MVA] from which the synthetic line limits are picked.
_RATINGS = np.array([65, 90, 120, 150, 185, 225, 275, 340, 420, 520, 640, 800, 1000,
                     1250, 1550, 1900, 2350, 2900, 3600, 4500, 5600, 7000]) / BASE_MVA


def _tree_and_gabriel(xy):
    """Euclidean minimum spanning tree and the remaining Gabriel-graph edges
    (both planar), shortest first."""
    n = len(xy)
    dist = np.hypot(*(xy[:, None] - xy[None]).transpose(2, 0, 1))
    near, link = dist[0].copy(), np.zeros(n, dtype=int)
    inside = np.zeros(n, dtype=bool)
    inside[0] = True
    tree = []
    for _ in range(n - 1):
        v = int(np.argmin(np.where(inside, np.inf, near)))
        tree.append((min(v, int(link[v])), max(v, int(link[v]))))
        inside[v] = True
        closer = dist[v] < near
        near[closer], link[closer] = dist[v][closer], v
    known = set(tree)
    extra = []
    for i in range(n):
        for j in range(i + 1, n):
            others = dist[i] ** 2 + dist[j] ** 2 < dist[i, j] ** 2
            others[[i, j]] = False
            if (i, j) not in known and not others.any():
                extra.append((dist[i, j], i, j))
    return tree, [(i, j) for _, i, j in sorted(extra)], dist


def synthetic500(seed=500):
    """Synthetic 500-bus, 750-line grid: ten planar 138 kV regions on a 5 x 2 layout,
    39 or 40 low-impedance 345 kV ties between neighbouring regions, 8 GW of demand,
    and four renewable-rich regions exporting to the rest.

    It is NOT a model of a real system.  Line ratings are the smallest conductor class
    that covers 125% of the base flow and 100% of the worst single-outage flow, so
    the grid is N-1 secure by construction; the IEEE cases are not.
    """
    from .contingency import OutageEngine       # deferred: contingency imports Grid
    rng = np.random.Generator(np.random.PCG64(seed))
    regions, per, cols = 10, 50, 5
    n = regions * per
    region = np.repeat(np.arange(regions), per)
    centre = np.array([(110.0 * (r % cols), 110.0 * (r // cols)) for r in range(regions)])
    xy = centre[region] + 100.0 * (rng.random((n, 2)) - 0.5)

    frm, to, x = [], [], []
    hubs = []
    for r in range(regions):
        at = np.flatnonzero(region == r)
        tree, extra, dist = _tree_and_gabriel(xy[at])
        for i, j in tree + extra[:71 - len(tree)]:
            frm.append(at[i]); to.append(at[j])
            x.append(0.0042 * max(dist[i, j], 2.0) * (0.8 + 0.4 * rng.random()))
        deg = np.bincount(np.array(tree + extra[:71 - len(tree)]).ravel(), minlength=per)
        hubs.append(at[np.argsort(-deg, kind="stable")[:8]])
    neighbours = [(r, s) for r in range(regions) for s in range(r + 1, regions)
                  if (s == r + 1 and s % cols) or s == r + cols]
    ties = []
    for r, s in neighbours:                    # three hub-to-hub ties per pair
        pairs = sorted((np.hypot(*(xy[i] - xy[j])), i, j) for i in hubs[r] for j in hubs[s])
        used = set()
        for d, i, j in pairs:
            if i not in used and j not in used and len(used) < 6:
                used |= {i, j}
                ties.append((d, i, j))
    ties += [ties[0]]                          # one double-circuit tie
    for d, i, j in ties:
        frm.append(i); to.append(j)
        x.append(0.0005 * d * (0.8 + 0.4 * rng.random()))
    frm, to = np.array(frm, dtype=np.int32), np.array(to, dtype=np.int32)
    b = 1.0 / np.array(x)

    pl = np.where(rng.random(n) < 0.7, 0.25 + rng.random(n) ** 3 * 2.5, 0.0)
    pl *= 80.0 / pl.sum()
    windy = np.isin(region, [0, 3, 6, 9])
    pmax, renewable = np.zeros(n), np.zeros(n)
    for r in range(regions):
        at = np.flatnonzero(region == r)
        conventional = np.concatenate([hubs[r][:3], rng.choice(at, 3, replace=False)])
        pmax[conventional] += 1.2 + 1.6 * rng.random(6)
        if windy[at[0]]:
            farms = rng.choice(at, 8, replace=False)
            renewable[farms] = 0.5 + 0.8 * rng.random(8)
    pg = pmax * (80.0 - renewable.sum()) / pmax.sum() + renewable
    grid = Grid(name="Synthetic-500", frm=frm, to=to, b=b, cap=np.ones(b.size), pg=pg, pl=pl,
                pmax=pmax + renewable, renewable=renewable, xy=xy, region=region)
    eng = OutageEngine(grid)
    single = np.flatnonzero(~eng.bridge)
    flows = eng.flows(single[:, None])[0]
    need = np.maximum(1.25 * np.abs(eng.f), np.abs(flows).max(axis=0))
    cap = _RATINGS[np.searchsorted(_RATINGS, need * (1 - 1e-12))]
    return replace(grid, cap=cap, notes={
        "seed": seed, "ties": len(ties), "lines_138kv": int(b.size - len(ties))})


def testbeds():
    return [ieee(k) for k in IEEE_CASES] + [synthetic500()]


def sanity(grid):
    """Connectivity, power balance and thermal-margin facts for one grid."""
    from .contingency import OutageEngine, graph_components
    eng = OutageEngine(grid)
    residual = np.abs(grid.incidence() @ eng.f - grid.p).max()
    loading = np.abs(eng.f) / grid.cap
    n1 = eng.flows(np.arange(grid.E)[:, None])[1]
    safe = n1 >= 0
    pairs = {(min(a, c), max(a, c)) for a, c in zip(grid.frm.tolist(), grid.to.tolist())}
    return {
        "grid": grid.name, "buses": grid.n, "lines": grid.E,
        "parallel_lines": grid.E - len(pairs),
        "components": int(graph_components(grid, np.empty((1, 0), dtype=np.int32))[0]),
        "bridges": int(eng.bridge.sum()),
        "demand_mw": float(grid.pl.sum() * BASE_MVA),
        "imbalance_pu": float(abs(grid.p.sum())),
        "max_nodal_residual_pu": float(residual),
        "generation_within_capacity": bool(np.all(grid.pg <= grid.pmax * (1 + 1e-12))),
        "max_base_loading": float(loading.max()),
        "median_base_loading": float(np.median(loading)),
        "n1_overload_fraction": float((n1[safe] > 1 + 1e-9).mean()),
        "n1_max_loading": float(n1[safe].max()),
    }
