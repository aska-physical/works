"""Global k-line sums of Gram determinants in polynomial time.

For line vectors u_e in R^d with weights w_e >= 0 and W = sum_e w_e u_e u_e^T,
the weighted Cauchy-Binet formula gives

    e_k(W) = sum over k-line sets S of  w_S det(U_S U_S^T),     w_S = prod_{e in S} w_e,

and Faddeev-LeVerrier gives the share of that sum carried by each line,

    sum over S containing e of  w_S det(U_S U_S^T) = w_e u_e^T B_{k-1}(W) u_e.

Cost: O(E d^2 + k d^3) instead of comb(E, k) determinants.

What the sum means depends on the factor U:

cut_factor      det(U_S U_S^T) = det Pi_SS = P(every line of S is in a random weighted
                spanning tree).  With d < n-1 slow modes it is a lower bound of that.
cycle_factor    det = det(I - Pi_SS) = tau(G \\ S)/tau(G), zero iff S islands the grid.
energy_factor   the cycle factor bordered with the scaled base flows; the sum exceeds
                the cycle sum by  sum_S w_S det(M_S) * dJ_S  exactly, where dJ_S is the
                rise of p^T theta caused by the outage.

With unit weights the full-rank sums carry no information about the grid beyond its
size: Pi is a projector, so e_k = comb(n-1, k) for the cut factor and
comb(E-n+1, k) for the cycle factor.  Every use as a ranking therefore rests on the
choice of w (or on truncating d), not on the identity.  None of these sums is a
line-flow or overload quantity.
"""
import numpy as np


def faddeev_leverrier(w_mat, k):
    """(e_0..e_k, B_0..B_{k-1}) of a square matrix; exact on Fraction object arrays."""
    eye = np.eye(w_mat.shape[0], dtype=int if w_mat.dtype == object else float)
    if w_mat.dtype == object:
        eye = eye.astype(object)
    e, adj, b = [1], [], eye
    for m in range(1, k + 1):
        adj.append(b)
        wb = w_mat @ b
        e.append(np.trace(wb) / m)
        b = e[m] * eye - wb
    return e, adj


def tuple_sums(u, w, k):
    """(e_k(W), per-line share of e_k(W)); the shares add up to k * e_k(W)."""
    e, adj = faddeev_leverrier(u.T @ (w[:, None] * u), k)
    return e[k], w * ((u @ adj[k - 1]) * u).sum(axis=1)


def elementary(w, k):
    """Elementary symmetric polynomials e_0..e_k of the weights; exact on Fractions."""
    e = [1] + [0] * k
    for x in w:
        for m in range(k, 0, -1):
            e[m] = e[m] + x * e[m - 1]
    return e


def islanding_loss(engine, w, k):
    """Per-line sum over S containing e of w_S (1 - tau(G \\ S)/tau(G)), and the total."""
    total, share = tuple_sums(cycle_factor(engine), w, k)
    e = elementary(w, k)
    without = np.zeros_like(w)                 # e_{k-1} of the other weights
    for m in range(k):
        without = e[m] - w * without
    return e[k] - total, w * without - share


def cut_factor(engine, d=None):
    """Rows u_e = sqrt(b_e) (L^{+1/2} b_e) in the d slowest Laplacian modes (default all)."""
    grid = engine.grid
    val, vec = np.linalg.eigh(grid.laplacian())
    d = grid.n - 1 if d is None else min(d, grid.n - 1)
    modes = vec[:, 1:d + 1] / np.sqrt(val[1:d + 1])
    return np.sqrt(grid.b)[:, None] * (modes[grid.frm] - modes[grid.to])


def cycle_factor(engine):
    """Orthonormal basis (E x (E-n+1)) of the weighted cycle space: U U^T = I - Pi."""
    val, vec = np.linalg.eigh(engine.Pi)
    r = engine.grid.E - engine.grid.n + 1
    if val[r - 1] > 0.5 or val[r] < 0.5:
        raise ValueError("Pi is not a rank n-1 projector")
    return vec[:, :r]


def energy_factor(engine):
    """Cycle factor bordered with the scaled base flow f_e / sqrt(b_e)."""
    return np.column_stack([cycle_factor(engine), engine.f / np.sqrt(engine.grid.b)])
