"""Construct integer oracles for batch kernels by scalar index contractions."""

from hashlib import shake_256
import json


def record(n, sample):
    # Separate deterministic streams keep cases invariant to batch ordering.
    stream = iter(shake_256(f"{n}/{sample}".encode()).digest(1024))
    axes = range(n)

    def draw(bound):
        width = (bound.bit_length() + 8) // 8
        value = int.from_bytes(bytes(next(stream) for _ in range(width)), "big")
        return value % (2 * bound + 1) - bound

    def square(f):
        return [[f(i, j) for j in axes] for i in axes]

    def covariance():
        # A Gram matrix plus a positive diagonal, bounded by 4*11^2+28.
        factor = square(lambda i, j: draw(11))
        return square(lambda i, j: sum(factor[i][k] * factor[j][k] for k in axes)
                      + (15 + draw(13) if i == j else 0))

    p, r, q = covariance(), covariance(), covariance()
    d = 257 + draw(255)
    h = square(lambda i, j: draw(512))
    k = square(lambda i, j: draw(512))
    a = square(lambda i, j: draw(8))
    x, z = ([draw(1 << 40) for _ in axes] for _ in range(2))
    if sample == 0:
        # A Kalman optimum and zero innovation.
        h = k = square(lambda i, j: int(i == j))
        d, r, z = 2, p, x
    elif sample == 1:
        # Coherent signs exercise high halves of the wide products.
        p = r = q = square(lambda i, j: 511 + int(i == j))
        d = 512
        h = square(lambda i, j: 512)
        k = square(lambda i, j: -512)
        a = square(lambda i, j: -8)
        x, z = [1 << 40] * n, [-(1 << 40)] * n
    elif sample == 2:
        h = square(lambda i, j: 0)
        d = 1
    elif sample in (3, 4):
        # Rank-one prior. At n=4, MP equals 2^31 + 2^18 or -2^31 + 2^18.
        d = 512
        sign = 1 if sample == 3 else -1
        p = square(lambda i, j: 512)
        h = square(lambda i, j: sign * 512)
        k = square(lambda i, j: -512)

    def bilinear(left, matrix, right):
        return sum(left[i] * matrix[i][j] * right[j] for i in axes for j in axes)

    m = square(lambda i, j: d * (i == j) - sum(k[i][t] * h[t][j] for t in axes))
    joseph = square(lambda i, j: bilinear(m[i], p, m[j]) + bilinear(k[i], r, k[j]))
    prediction = square(lambda i, j: bilinear(a[i], p, a[j]) + q[i][j])

    def apply(matrix, state):
        return [sum(row[j] * state[j] for j in axes) for row in matrix]

    innovation = [zi - yi for zi, yi in zip(z, apply(h, x))]
    # Stack n outputs for each basis initial state. Column dot products
    # give the finite-horizon observability Gramian.
    columns = []
    for i in axes:
        state = [int(i == j) for j in axes]
        observed = []
        for _ in axes:
            observed.extend(apply(h, state))
            state = apply(a, state)
        columns.append(observed)
    gramian = square(lambda i, j: sum(u*v for u, v in zip(columns[i], columns[j])))

    def entries(*matrices):
        return [entry for matrix in matrices for row in matrix for entry in row]

    return [n, d, *entries(p, h, k, r, a, q), *x, *z,
            *entries(joseph, prediction), *innovation, *entries(gramian)]


if __name__ == "__main__":
    for dimension in (2, 4):
        for index in range(256):
            print(json.dumps(record(dimension, index), separators=(",", ":")))
