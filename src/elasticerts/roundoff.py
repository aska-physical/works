"""Binary64 contrasts. No floating-point value enters an exact certificate."""

from fractions import Fraction as Q
from math import sqrt

if __name__ == "__main__":
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from elasticerts.elasticity import stiffness


def cholesky_residuals(matrix):
    """Textbook unpivoted binary64 Cholesky, subtracting products in order."""
    n = len(matrix)
    lower = [[0.0] * n for _ in range(n)]
    diagonals = []
    for i, row in enumerate(matrix):
        for j in range(i + 1):
            value = float(row[j])
            for k in range(j):
                value -= lower[i][k] * lower[j][k]
            if i == j:
                diagonals.append(value)
                if value <= 0:
                    return tuple(diagonals)
                lower[i][i] = sqrt(value)
            else:
                lower[i][j] = value / lower[j][j]
    return tuple(diagonals)


def contrasts():
    """Compare exact stability and one numerical decision for the same data."""
    cases = {
        "nearly_incompressible": ("isotropic", (499999999, 1)),
        "soft_axis": ("hexagonal", (500000001, 499999999, 499999999, 499999998, 1)),
        "lost_positive": ("cubic", (1 + Q(1, 2**54), 1, 2)),
        "false_positive": ("cubic", (2, 2 + Q(1, 2**55), 1)),
        "lost_shear": ("isotropic", (5 * 10**17 - 1, 1)),
    }
    result = {}
    for name, (family, parameters) in cases.items():
        proof = stiffness(family, parameters)
        matrix = proof["matrix"]
        residuals = cholesky_residuals(matrix)
        # Compare the pivot of interest before any early stop.
        i = 2 if family == "hexagonal" else 1
        result[name] = dict(stable=proof["stable"], cholesky=min(residuals) > 0,
                            pivot_index=i + 1, exact_pivot=proof["ldl"]["pivots"][i],
                            rounded_pivot=residuals[i], minor=proof["ldl"]["minors"][i],
                            residuals=residuals,
                            exact_mode=matrix[0][0] - matrix[0][1],
                            rounded_mode=float(matrix[0][0]) - float(matrix[0][1]))
    return result


def locking():
    """Unit square bilinear interpolation of (x², -2xy), with shear modulus 1.

    The interpolant (x, -2xy) has divergence 1-2x. Its mean square is 1/3.
    For the load given by the exact solution's elastic bilinear form, the
    projection onto the span of the interpolant has amplitude 3/(3+lambda/6).
    """
    nu = Q(1, 2) - Q(1, 10**9)
    lam = 2 * nu / (1 - 2 * nu)
    vf = float(nu)
    rounded = 2 * vf / (1 - 2 * vf)
    div2 = 1 - 4*Q(1, 2) + 4*Q(1, 3)
    penalty = lam * div2 / 2
    shear = 1 + 4*Q(1, 3) + 2*Q(1, 3)
    mixed = 2*Q(1, 2) + 4*Q(1, 3) + 2*Q(1, 3)
    return dict(nu=nu, lam=lam, drift=Q.from_float(rounded) - lam,
                penalty=penalty, amplitude=mixed/(shear + penalty))
