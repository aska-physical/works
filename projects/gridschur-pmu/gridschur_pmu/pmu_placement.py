"""PMU placement and disturbance detection under spatially correlated ambient noise.

Model.  PMU i reads the deviation of the bus angle from its last scheduled value,

    y_i = (H x)_i + n_i,    x ~ N(0, I_d),    n ~ N(0, Sigma_N),
    Sigma_N(rho) = s^2 I + (1 - rho) diag(v) + rho A A^T,     v = diag(A A^T).

A = L^+ F maps a few weather/load fronts (columns of F, in per-unit injection) to bus
angles, so ambient swings are correlated across the grid.  The diagonal of Sigma_N does
not depend on rho: a planner who assumes uncorrelated noise sees the same problem at
every rho, and at rho = 0 that planner is exactly right.

Placement maximises the information about x with the ambient fronts marginalised out,

    I(S) = 1/2 logdet(I + H_S^T Sigma_N,SS^{-1} H_S)
         = 1/2 [logdet(Sigma_N + H H^T)_SS - logdet(Sigma_N)_SS].

Two facts that follow from this form and that the code relies on:

* I(S) is monotone but NOT submodular when rho > 0, because it is a difference of two
  submodular functions; two sensors sharing noise can be worth far more together than
  apart.  Plain lazy greedy (CELF) treats stale gains as upper bounds, which is
  invalid here, and greedy itself has no (1 - 1/e) guarantee.
* Sigma_N >= (1 - rho) diag(Sigma_N), so whitening cannot raise the deflection of any
  signal above 1/(1 - rho) times the value computed from the diagonal alone.
"""
import heapq
from dataclasses import dataclass

import numpy as np
import scipy.linalg as sla
from scipy.stats import chi2, ncx2, rankdata

SENSOR_STD = np.deg2rad(0.01)        # PMU angle noise
LOAD_SWING, RENEWABLE_SWING = 0.01, 0.05     # ambient swing as a fraction of injection
CHANNEL_SNR = 0.1                    # mean per-bus SNR of every target signal


@dataclass(frozen=True)
class Problem:
    H: np.ndarray            # n x d signal sensitivities, unit prior on x
    cov: np.ndarray          # Sigma_N
    floor: np.ndarray        # noise variance of each bus given x and the fronts
    rho: float
    modes: int               # leading columns of H that are oscillation modes

    @property
    def n(self):
        return self.H.shape[0]

    @property
    def attacks(self):
        """Columns of H that are injection-attack signatures."""
        return self.H[:, self.modes:]


# -- problem construction ----------------------------------------------------

def hop_distance(grid):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import shortest_path
    graph = coo_matrix((np.ones(grid.E), (grid.frm, grid.to)), shape=(grid.n, grid.n))
    return shortest_path(graph, directed=False, unweighted=True)


def ambient_factor(grid, engine, fronts):
    """Bus-angle response A = L^+ F to `fronts` smooth weather/load patterns.

    Front centres are spread by farthest-point selection.  The injection swing at
    bus i has standard deviation 1% of its demand plus 5% of its renewable output,
    split over the fronts by a Gaussian kernel of distance.
    """
    if grid.xy is not None:
        dist = np.hypot(*(grid.xy[:, None] - grid.xy[None]).transpose(2, 0, 1))
    else:
        dist = hop_distance(grid)
    centres = [int(np.argmin(dist.sum(axis=1)))]
    while len(centres) < fronts:
        centres.append(int(np.argmax(dist[:, centres].min(axis=1))))
    d = dist[:, centres]
    scale = np.median(d.min(axis=1)) + 1e-9
    kernel = np.exp(-0.5 * (d / (1.5 * scale)) ** 2) + 1e-12
    kernel /= np.linalg.norm(kernel, axis=1, keepdims=True)
    swing = LOAD_SWING * grid.pl + RENEWABLE_SWING * grid.renewable
    a = engine.ginv @ (swing[:, None] * kernel)
    return a - a.mean(axis=0)


def slow_modes(grid, count):
    """Shapes of the slowest electromechanical modes, L v = lambda M v, with inertia M
    proportional to conventional capacity plus a small load inertia."""
    inertia = grid.pmax - grid.renewable + 0.05 * grid.pl + 0.01
    _, vec = sla.eigh(grid.laplacian(), np.diag(inertia), subset_by_index=[1, count])
    return vec - vec.mean(axis=0)


def build_problem(grid, engine, rho, fronts, modes=3, attacks=5):
    """Targets: the slowest modes and load-redistribution attacks (a false transfer
    across the terminals) on the most loaded lines.  Every column of H is scaled to a
    mean per-bus SNR of 0.1, so each signal is buried in ambient noise at a single
    bus; the scaling is the same at every rho."""
    a = ambient_factor(grid, engine, fronts)
    v = (a * a).sum(axis=1)
    cov = rho * (a @ a.T)
    floor = SENSOR_STD ** 2 + (1.0 - rho) * v
    cov[np.diag_indices(grid.n)] = SENSOR_STD ** 2 + v
    top = np.argsort(-np.abs(engine.f) / grid.cap, kind="stable")[:attacks]
    fdi = engine.ginv[:, grid.frm[top]] - engine.ginv[:, grid.to[top]]
    h = np.column_stack([slow_modes(grid, modes), fdi - fdi.mean(axis=0)])
    h *= np.sqrt(CHANNEL_SNR / np.mean(h * h / np.diag(cov)[:, None], axis=0))
    return Problem(h, cov, floor, rho, modes)


def outage_signatures(grid, engine):
    """(lines, angle change caused by the unreported loss of each non-bridge line)."""
    lines = np.flatnonzero(~engine.bridge & (np.abs(engine.f) > 1e-9))
    col = engine.ginv[:, grid.frm[lines]] - engine.ginv[:, grid.to[lines]]
    sig = col * engine.f[lines] / (1.0 - np.diag(engine.Pi)[lines])
    return lines, sig - sig.mean(axis=0)


# -- information and estimation ----------------------------------------------

def _logdet(c):
    return 2.0 * np.log(np.diag(np.linalg.cholesky(c))).sum()


def information(prob, sites):
    """I(x; y_S) in nats under the true noise covariance."""
    s = np.asarray(sites, dtype=int)
    if s.size == 0:
        return 0.0
    c, h = prob.cov[np.ix_(s, s)], prob.H[s]
    return 0.5 * _logdet(np.eye(h.shape[1]) + h.T @ np.linalg.solve(c, h))


def estimation_mse(prob, sites, assume_diagonal=False):
    """Mean squared error per target of the linear estimator of x (prior variance 1).

    With assume_diagonal the estimator is built from diag(Sigma_N) but its error is
    evaluated under the true Sigma_N.
    """
    s = np.asarray(sites, dtype=int)
    c, h = prob.cov[np.ix_(s, s)], prob.H[s]
    used = np.diag(np.diag(c)) if assume_diagonal else c
    gain = np.linalg.solve(used + h @ h.T, h).T
    err = np.eye(h.shape[1]) - gain @ h
    return np.diag(err @ err.T + gain @ c @ gain.T)


# -- placement ---------------------------------------------------------------

class _Schur:
    """Conditional variances of all buses given a growing set, by pivoted Cholesky.
    Each added sensor costs O(n t) and yields the exact gain of every candidate."""

    def __init__(self, cov, m):
        self.cov, self.var = cov, np.diag(cov).copy()
        self.rows, self.t = np.empty((cov.shape[0], m)), 0

    def add(self, j):
        g = self.rows[:, :self.t]
        c = (self.cov[:, j] - g @ g[j]) / np.sqrt(self.var[j])
        self.rows[:, self.t] = c
        self.t += 1
        self.var -= c * c


def greedy(prob, m):
    """Exact greedy placement: (sites, gain of each step in nats)."""
    noise, total = _Schur(prob.cov, m), _Schur(prob.cov + prob.H @ prob.H.T, m)
    free = np.ones(prob.n, dtype=bool)
    sites, gains = [], []
    for _ in range(m):
        with np.errstate(divide="ignore", invalid="ignore"):
            g = np.where(free, 0.5 * np.log(total.var / noise.var), -np.inf)
        j = int(np.argmax(g))
        sites.append(j)
        gains.append(float(g[j]))
        free[j] = False
        noise.add(j)
        total.add(j)
    return sites, gains


def lazy_greedy(prob, m, certified=True):
    """Lazy greedy: (sites, gains, number of candidate evaluations).

    certified=False is textbook CELF, which reuses old gains as upper bounds and can
    therefore miss the best sensor when noise is correlated.  certified=True uses

        gain_j(S) <= 1/2 log( var(y_j | y_S') / nu_j ),   S' any earlier subset of S,
        nu_j = 1 / (Sigma_N^{-1})_jj = var(n_j | all other n),

    which holds because the numerator only shrinks as S grows and var(n_j | n_S) can
    never drop below nu_j.  It reproduces exact greedy.
    """
    tot = prob.cov + prob.H @ prob.H.T
    n = prob.n
    nu = 1.0 / np.diag(np.linalg.inv(prob.cov))
    gy, gn = np.zeros((n, m)), np.zeros((n, m))
    vy, vn = np.diag(tot).copy(), np.diag(prob.cov).copy()
    seen = np.zeros(n, dtype=int)
    sites, gains, evals = [], [], 0

    def refresh(j):                                 # bring candidate j up to date
        for q in range(seen[j], len(sites)):
            p = sites[q]
            gy[j, q] = (tot[j, p] - gy[j, :q] @ gy[p, :q]) / np.sqrt(vy[p])
            gn[j, q] = (prob.cov[j, p] - gn[j, :q] @ gn[p, :q]) / np.sqrt(vn[p])
            vy[j] -= gy[j, q] ** 2
            vn[j] -= gn[j, q] ** 2
        seen[j] = len(sites)
        return 0.5 * np.log(vy[j] / vn[j])

    bound = lambda j: 0.5 * np.log(vy[j] / nu[j])
    heap = [(-(bound(j) if certified else np.inf), j) for j in range(n)]
    heapq.heapify(heap)
    for _ in range(m):
        best, best_gain, popped = -1, -np.inf, []
        while heap and -heap[0][0] >= best_gain:
            _, j = heapq.heappop(heap)
            g = refresh(j)
            evals += 1
            popped.append((j, g))
            if g > best_gain or (g == best_gain and j < best):
                best, best_gain = j, g
        for j, g in popped:
            if j != best:
                heapq.heappush(heap, (-(bound(j) if certified else g), j))
        sites.append(best)
        gains.append(float(best_gain))
    return sites, gains, evals


def exchange(prob, sites, sweeps=5):
    """Improve a placement by single-sensor swaps until none helps."""
    sites, value = list(sites), information(prob, sites)
    for _ in range(sweeps):
        changed = False
        for q in range(len(sites)):
            rest = sites[:q] + sites[q + 1:]
            c, h = prob.cov[np.ix_(rest, rest)], prob.H[rest]
            cross = prob.cov[:, rest]
            ty, hy = c + h @ h.T, cross + prob.H @ h.T
            vn = np.diag(prob.cov) - np.einsum("ij,ij->i", cross, np.linalg.solve(c, cross.T).T)
            vy = (np.diag(prob.cov) + (prob.H ** 2).sum(axis=1)
                  - np.einsum("ij,ij->i", hy, np.linalg.solve(ty, hy.T).T))
            vn[rest], vy[rest] = 1.0, 1.0
            j = int(np.argmax(vy / vn))
            new = information(prob, rest + [j])
            if new > value + 1e-10:
                sites, value, changed = sites[:q] + [j] + sites[q + 1:], new, True
        if not changed:
            break
    return sites, value


def diagonal_greedy(prob, m):
    """Greedy D-optimal placement that ignores noise correlation."""
    diag = Problem(prob.H, np.diag(np.diag(prob.cov)), np.diag(prob.cov), 0.0, prob.modes)
    return greedy(diag, m)[0]


def betweenness(grid):
    """Unweighted shortest-path betweenness of each bus (Brandes)."""
    nbr = [set() for _ in range(grid.n)]
    for a, c in zip(grid.frm.tolist(), grid.to.tolist()):
        nbr[a].add(c)
        nbr[c].add(a)
    score = np.zeros(grid.n)
    for s in range(grid.n):
        order, paths, dist = [s], [0] * grid.n, [-1] * grid.n
        before = [[] for _ in range(grid.n)]
        paths[s], dist[s] = 1, 0
        for v in order:
            for u in nbr[v]:
                if dist[u] < 0:
                    dist[u] = dist[v] + 1
                    order.append(u)
                if dist[u] == dist[v] + 1:
                    paths[u] += paths[v]
                    before[u].append(v)
        dep = [0.0] * grid.n
        for u in reversed(order):
            for v in before[u]:
                dep[v] += paths[v] / paths[u] * (1.0 + dep[u])
            if u != s:
                score[u] += dep[u]
    return score / 2.0


def central_sites(score, m):
    return np.argsort(-np.asarray(score, dtype=float), kind="stable")[:m].tolist()


# -- detection ---------------------------------------------------------------

def glrt_matrix(cov, signal, assume_diagonal=False):
    """(root, rank): the statistic for y = signal * x + noise, x unknown, is
    |root @ y|^2, chi-square with `rank` degrees of freedom under the assumed noise."""
    used = np.diag(np.diag(cov)) if assume_diagonal else cov
    white = np.linalg.inv(np.linalg.cholesky(used))
    u, sv, _ = np.linalg.svd(white @ signal, full_matrices=False)
    rank = int((sv > sv[0] * 1e-10).sum())
    return u[:, :rank].T @ white, rank


def glrt_exact(cov, signal, shift, far=0.01):
    """Closed-form (deflection, detection rate at `far`) of the whitened GLRT for a
    disturbance with mean `shift` at the sensors."""
    root, rank = glrt_matrix(cov, signal)
    lam = float(((root @ shift) ** 2).sum())
    return lam, float(ncx2.sf(chi2.isf(far, rank), rank, lam))


def deflections(cov, signals):
    """Output SNR of each signal column with (whitened, diagonal-noise) matched
    filters, both evaluated under the true covariance."""
    best = np.einsum("ij,ij->j", signals, np.linalg.solve(cov, signals))
    naive = signals / np.diag(cov)[:, None]
    power = np.einsum("ij,ij->j", naive, cov @ naive)
    return best, np.einsum("ij,ij->j", signals, naive) ** 2 / power


def roc_summary(null, alt, far=0.01):
    """(AUC, detection rate) with the threshold set at the empirical 1 - far quantile."""
    ranks = rankdata(np.concatenate([null, alt]))
    auc = (ranks[null.size:].sum() - alt.size * (alt.size + 1) / 2) / (null.size * alt.size)
    return float(auc), float((alt > np.quantile(null, 1.0 - far)).mean())


def detect_attacks(prob, sites, size, trials, rng, assume_diagonal=False):
    """Monte Carlo GLRT for a single injection attack of `size` prior standard
    deviations on a random target line.  Returns (AUC, detection rate at 1% false
    alarms, actual false-alarm rate at the detector's own nominal 1% threshold)."""
    s = np.asarray(sites, dtype=int)
    cov, sig = prob.cov[np.ix_(s, s)], prob.attacks[s]
    root, rank = glrt_matrix(cov, sig, assume_diagonal)
    chol = np.linalg.cholesky(cov)
    null = ((rng.standard_normal((trials, s.size)) @ chol.T @ root.T) ** 2).sum(axis=1)
    which = rng.integers(0, sig.shape[1], trials)
    y = rng.standard_normal((trials, s.size)) @ chol.T + size * sig.T[which]
    alt = ((y @ root.T) ** 2).sum(axis=1)
    return (*roc_summary(null, alt), float((null > chi2.isf(0.01, rank)).mean()))


def detect_outages(prob, signatures, sites, trials, rng, assume_diagonal=False):
    """Monte Carlo bank detector for one unreported line outage: the largest squared
    normalised matched-filter output over all candidate lines.  Returns (AUC,
    detection rate at 1% false alarms, rate of naming the right line)."""
    s = np.asarray(sites, dtype=int)
    cov, sig = prob.cov[np.ix_(s, s)], signatures[s]
    used = np.diag(np.diag(cov)) if assume_diagonal else cov
    filt = np.linalg.solve(used, sig)
    chol = np.linalg.cholesky(cov)
    norm = np.sqrt(np.einsum("ij,ij->j", sig, filt))
    filt /= np.where(norm > 0, norm, np.inf)
    null = ((rng.standard_normal((trials, s.size)) @ chol.T @ filt) ** 2).max(axis=1)
    which = rng.integers(0, sig.shape[1], trials)
    y = rng.standard_normal((trials, s.size)) @ chol.T + sig.T[which]
    out = (y @ filt) ** 2
    auc, rate = roc_summary(null, out.max(axis=1))
    return auc, rate, float((out.argmax(axis=1) == which).mean())


# -- information audit ---------------------------------------------------------

def prefix_audit(prob, sites):
    """Chain-rule ledger: information added by each sensor given the complete prefix
    of earlier ones.  The entries sum to I(x; y_S)."""
    return [information(prob, sites[:t + 1]) - information(prob, sites[:t])
            for t in range(len(sites))]


def processed_information(prob, sites, a):
    """I(x; A y_S) for a linear post-processor A applied to the sensor vector."""
    s = np.asarray(sites, dtype=int)
    c, h = a @ prob.cov[np.ix_(s, s)] @ a.T, a @ prob.H[s]
    return 0.5 * (_logdet(c + h @ h.T) - _logdet(c))
