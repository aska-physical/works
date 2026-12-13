"""Construct and reproduce the rational witness tables from integer parameters."""

import argparse
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SIZE = 128
ZERO = (0,) * 6
IDENTITY = (1, 1, 1, 0, 0, 0)


def parameters(family, i):
    """Fixed small integers independent of any random library or machine state."""
    return hashlib.sha256(f"{family}/{i}".encode("ascii")).digest()


def positive(a, b):
    return F(1 + a % 37, 1 + b % 13)


def scale(k, a):
    return tuple(k * x for x in a)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def dot(a, b):
    return sum((1 if j < 3 else 2) * x * y for j, (x, y) in enumerate(zip(a, b)))


def vm2(a):
    """Squared equivalent stress on traceless tensors."""
    return F(3, 2) * dot(a, a)


def rotation(i, t):
    # Integer quaternion, with periodic single-axis Pythagorean rotations.
    w = 1 + t[0] % 9
    if i % 4 == 0:
        v = [0, 0, 0]
        v[(i // 4) % 3] = 1 + t[1] % 7
        x, y, z = v
    else:
        x, y, z = (u % 15 - 7 for u in t[1:4])
    n = w*w + x*x + y*y + z*z
    numerators = (
        (n - 2*(y*y + z*z), 2*(x*y - z*w), 2*(x*z + y*w)),
        (2*(x*y + z*w), n - 2*(z*z + x*x), 2*(y*z - x*w)),
        (2*(x*z - y*w), 2*(y*z + x*w), n - 2*(x*x + y*y)),
    )
    return tuple(scale(F(1, n), row) for row in numerators)


def rotate(a, q):
    x, y, z, u, v, w = a
    matrix = ((x, u, w), (u, y, v), (w, v, z))
    positions = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0))
    return tuple(sum(q[i][k] * matrix[k][l] * q[j][l]
                     for k in range(3) for l in range(3))
                 for i, j in positions)


def invariants(i):
    t = parameters("invariants", i)
    special = (ZERO, scale(-7, IDENTITY), (3, 0, 0, 0, 0, 0),
               (5, 5, 0, 0, 0, 0), (2, 0, -2, 0, 0, 0),
               (0, 0, 0, 4, 0, 0), (0, 0, 0, 0, -3, 0),
               (0, 0, 0, 0, 0, 6), (0, 0, 0, 1, 1, 1))
    sigma = special[i] if i < len(special) else tuple(
        F(t[j] - 128, 1 + t[j+6] % 13) for j in range(6))
    i1 = sum(sigma[:3])
    p = F(i1, 3)
    s = add(sigma, scale(-p, IDENTITY))
    x, y, z, u, v, w = s
    j2 = F(dot(s, s), 2)
    j3 = x*y*z + 2*u*v*w - x*v*v - y*w*w - z*u*u
    alpha = (0, 10**5, -10**5)[i] if i < 3 else F(t[12] - 128, t[13] + 1)
    q = rotation(i, t[14:])
    return dict(sigma=sigma, p=p, s=s, i1=i1, j2=j2, j3=j3,
                disc=4*j2**3 - 27*j3**2, alpha=alpha, q=q,
                rotated=rotate(sigma, q), shifted=add(sigma, scale(alpha, IDENTITY)))


def envelope(i):
    t = parameters("envelope", i)
    cases = ((1, 0, 0), (1, 1, 0), (0, 0, -1), (0, -1, -1),
             (F(11, 20), 0, F(-11, 20)), (F(1, 2), 0, F(-1, 2)),
             (1, 0, -1), (1, 1, 1))
    if i < 32:
        y = (1, F(7, 4), F(10, 9), F(5, 11))[i // len(cases)]
        principal = scale(y, cases[i % len(cases)])
    elif i == 32:
        # 3² + 3·5 + 5² = 7², a yield point with three distinct stresses.
        y, principal = 1, (F(3, 7), 0, F(-5, 7))
    else:
        y = positive(t[0], t[1])
        m = F(t[2] - 128, t[3] + 1)
        a, b = (y * F(t[j] % 24 + 1, 20) for j in (4, 5))
        principal = (m + a, m, m - b)
    high, mid, low = principal
    vm_sq = F((high - mid)**2 + (mid - low)**2 + (low - high)**2, 2)
    tr_sq = (high - low)**2
    return dict(principal=principal, y=y, vm2=vm_sq, tr2=tr_sq,
                vm_ok=vm_sq <= y*y, tr_ok=tr_sq <= y*y,
                lower=4*vm_sq - 3*tr_sq, upper=4*tr_sq - 4*vm_sq)


def direction(t):
    """Rational points on vm² = w² + 3(x² + u² + v² + z²) = 1."""
    h = 1 + t[0] % 13
    r = tuple(b % 11 - 5 for b in t[1:5])
    d = 3 * sum(b*b for b in r)
    w = F(h*h - d, h*h + d)
    x, u, v, z = scale(F(2*h, h*h + d), r)
    return (2*w/3, -w/3+x, -w/3-x, u, v, z)


def convexity(i):
    t = parameters("convexity", i)
    y = positive(t[0], t[1])
    a = scale(y, direction(t[2:7]))
    b = scale(y, direction(t[7:12]))
    mode = i % 8
    if mode == 0:
        b = a
    elif mode == 1:
        b = scale(-1, a)
    elif mode == 2:
        a = ZERO
    elif mode >= 4:
        a = scale(F(1 + t[12] % 15, 16), a)
        b = scale(F(1 + t[13] % 15, 16), b)
    theta = {1: F(1, 2), 3: 0, 4: 1}.get(i, F(1 + t[14] % 31, 32))
    mix = add(scale(theta, a), scale(1 - theta, b))
    return dict(a=a, b=b, y=y, theta=theta, mix=mix,
                gram=dot(a, a)*dot(b, b) - dot(a, b)**2,
                jensen=theta*vm2(a) + (1-theta)*vm2(b) - vm2(mix),
                slack=y*y - vm2(mix))


def radial_return(i):
    t = parameters("return", i)
    y, g = positive(t[0], t[1]), positive(t[2], t[3])
    vm = y + positive(t[4], t[5])
    p = F(t[6] - 128, t[7] + 1)
    unit = direction(t[8:13]) if i else (F(2, 3), F(-1, 3), F(-1, 3), 0, 0, 0)
    trial = scale(vm, unit)
    plus = scale(y / vm, trial)
    full = add(plus, scale(p, IDENTITY))
    dl = (vm - y) / (3*g)
    dep = scale(3*dl / (2*y), plus)
    boundary = scale(y, direction(t[13:18]))
    star = (plus, scale(-1, plus), ZERO, boundary,
            scale(F(1 + t[18] % 15, 16), boundary))[i % 5]
    return dict(trial=trial, vm=vm, p=p, y=y, g=g, dl=dl, plus=plus,
                dep=dep, star=star, normal=dot(add(plus, scale(-1, star)), dep),
                full=full, work=dot(full, dep))


def rational_array(x):
    if isinstance(x, bool):
        return x
    if isinstance(x, tuple):
        return [rational_array(v) for v in x]
    return [x.numerator, x.denominator]


def encode(row):
    values = {k: rational_array(v) for k, v in row.items()}
    return (json.dumps(values, sort_keys=True, separators=(",", ":")) + "\n").encode("ascii")


def publish_or_check(name, data, write):
    path = ROOT / name
    if write:
        path.write_bytes(data)
    elif not path.is_file() or path.read_bytes() != data:
        raise SystemExit(f"Reproduction failed for {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace tables and checksums")
    write = parser.parse_args().write
    tables = {"invariants": invariants, "envelope": envelope,
              "convexity": convexity, "return": radial_return}
    if write:
        (ROOT / "data").mkdir(exist_ok=True)
    payload = {}
    for name, row in tables.items():
        filename = f"data/{name}.jsonl"
        payload[filename] = b"".join(encode(row(i)) for i in range(SIZE))
        publish_or_check(filename, payload[filename], write)
    batches = "data/batches.jsonl"
    payload[batches] = (ROOT / batches).read_bytes()
    sums = "".join(f"{hashlib.sha256(data).hexdigest()}  {name}\n"
                   for name, data in sorted(payload.items()))
    publish_or_check("SHA256SUMS", sums.encode("ascii"), write)
    print(f"Rational tables {'written' if write else 'reproduced'}: {len(tables)} × {SIZE}")


if __name__ == "__main__":
    main()
