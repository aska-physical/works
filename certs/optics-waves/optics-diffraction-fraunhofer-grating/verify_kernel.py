"""Check multi-slit certificates with rational identities and cyclic integer rings."""

import json
from copy import deepcopy
from fractions import Fraction
from math import gcd
from pathlib import Path

GRID = sorted(
    Fraction(a, b)
    for b in range(1, 13)
    for a in range(-b, b + 1)
    if gcd(a, b) == 1
)
COUNTS = range(2, 25)
FIELDS = {"n", "u", "intensity", "dark", "secondary", "dft", "samples"}


def require(condition, label):
    if not condition:
        raise ValueError(label)


def polynomial(coeffs, degree):
    require(type(coeffs) is list and len(coeffs) == degree + 1, "degree")
    require(all(type(c) is int for c in coeffs) and coeffs[-1] > 0, "coefficients")


def evaluate(coeffs, x):
    """Use a common denominator for the power basis."""
    a, b = x.as_integer_ratio()
    degree = len(coeffs) - 1
    value = sum(c * a**j * b**(degree - j) for j, c in enumerate(coeffs))
    return Fraction(value, b**degree)


def sample(n, row, x):
    older, u = 0, 1
    for _ in range(1, n):
        older, u = u, 2 * x * u - older
    require(u == evaluate(row["u"], x), "U recurrence")
    intensity = evaluate(row["intensity"], x)
    require(intensity == u * u, "U square")

    # Write the j-th phasor as a + i b sin(2 beta), with a, b rational.
    y = 2 * x * x - 1
    s2 = 1 - y * y
    a, b = 1, 0
    real = imag = 0
    for _ in range(n):
        real += a
        imag += b
        a, b = y * a - s2 * b, a + y * b
    require(real**2 + s2 * imag**2 == intensity, "phasor norm")

    # Count ordered slit pairs of each nonzero separation.
    pair_sum = n
    previous, current = 1, y
    for j in range(1, n):
        pair_sum += 2 * (n - j) * current
        previous, current = current, 2 * y * current - previous
    require(pair_sum == intensity, "autocorrelation")
    require((1 - y) * intensity == 1 - current, "T polynomial")
    if y == 1:
        require(u == n * x**(n - 1) and intensity == n**2, "principal maximum")
    else:
        require(intensity == (1 - current) / (1 - y), "T quotient")
    return [str(x), str(u), str(intensity)]


def primitive_filter(period):
    """Product of (1 - z^d) for proper divisors d, modulo z^period - 1.

    It kills every nonprimitive root and is nonzero at every primitive root.
    """
    values = [1] + [0] * (period - 1)
    for d in range(1, period):
        if period % d == 0:
            values = [value - values[i - d] for i, value in enumerate(values)]
    require(any(values), "empty primitive filter")
    return values


def vanishes(coeffs, p, mask):
    """Test f((z^p + z^-p)/2) at every primitive root by clearing 2^deg(f)."""
    period = len(mask)
    total = [0] * period
    power = mask
    for j, c in enumerate(coeffs):
        weight = c << (len(coeffs) - 1 - j)
        for k, value in enumerate(power):
            total[k] += weight * value
        power = [power[k - p] + power[(k + p) % period] for k in range(period)]
    return not any(total)


def check_dark(n, row):
    dark = row["dark"]
    require(type(dark) is list and len(dark) == n - 1, "dark count")
    mask = primitive_filter(2 * n)
    for p, factor in enumerate(dark, start=1):
        # Primitive conjugates pair under inversion for order > 2.
        order = 2 * n // gcd(p, 2 * n)
        totient = sum(gcd(j, order) == 1 for j in range(order))
        polynomial(factor, totient // 2)
        require(gcd(*factor) == 1, "factor content")
        require(vanishes(factor, p, mask), f"dark factor p={p}")
        require(vanishes(row["u"], p, mask), f"dark U p={p}")

    # cos(pi p/n) decreases strictly. These n-1 distinct roots exhaust U.
    # Each internal gap has a positive maximum of U^2 and thus a root of U'.
    # The degree of U' leaves no further stationary points away from the zeros.
    derivative = [j * c for j, c in enumerate(row["u"]) if j]
    gaps = len(dark) - 1
    require(derivative[-1] != 0 and len(derivative) - 1 == gaps, "interlacing")
    require(type(row["secondary"]) is int and row["secondary"] == gaps, "maxima")


def check_row(n, row):
    require(type(row) is dict and set(row) == FIELDS, "schema")
    require(type(row["n"]) is int and row["n"] == n, "slit count")
    polynomial(row["u"], n - 1)
    polynomial(row["intensity"], 2 * n - 2)
    check_dark(n, row)

    # More distinct points than the highest degree even before cancellation
    # in real^2 + (1-y^2) imag^2. The T identity is cross-multiplied at y=1.
    require(len(set(GRID)) > 4 * (n - 1), "insufficient identity grid")
    expected = [sample(n, row, x) for x in GRID]
    require(row["samples"] == expected, "sample values or coverage")

    dft = row["dft"]
    require(type(dft) is list and all(type(v) is int for v in dft), "DFT types")
    # The j=0 value is the endpoint. Every other value was proved dark above.
    require(dft == [n**2] + [0] * len(row["dark"]), "DFT bins")
    diagonal = sum((j - k) % n == 0 for j in range(n) for k in range(n))
    require(Fraction(sum(dft), n) == diagonal == n, "Parseval")


def noninteger(_):
    raise ValueError("noninteger JSON number")


def decode(line):
    row = json.loads(line, parse_float=noninteger, parse_constant=noninteger)
    canonical = json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n"
    require(line == canonical.encode("ascii"), "noncanonical JSON")
    return row


def verify(lines):
    require(len(lines) == len(COUNTS), "row count")
    for n, line in zip(COUNTS, lines):
        try:
            check_row(n, decode(line))
        except ValueError as error:
            raise ValueError(f"kernel N={n}: {error}") from error


def reject(test, *args):
    try:
        test(*args)
    except ValueError:
        return
    raise RuntimeError("kernel corruption escaped detection")


def mutation_tests(lines):
    # Work on decoded claims too, so a matching digest cannot mask a defect.
    reject(verify, lines[:-1])
    reject(verify, [lines[1], *lines[1:]])
    reject(decode, b'{"n":2,"n":2}\n')
    reject(decode, b'{"n":2.0}\n')
    killed = 4
    n = 5
    original = decode(lines[n - 2])
    for path, replacement in [
        (("extra",), 0),
        (("n",), 6),
        (("u", 1), False),
        (("u", 0), 2),
        (("intensity", 3), 1),
        (("intensity",), original["intensity"] + [0]),
        (("dark", 0), original["dark"][1]),  # Same degree, wrong phase.
        (("dark", 0), [2 * c for c in original["dark"][0]]),
        (("dark",), original["dark"][:-1]),
        (("secondary",), n - 1),
        (("dft",), [n**2 - 1, 1, 0, 0, 0]),  # Preserves the mean.
        (("dft", 2), False),
        (("samples",), original["samples"][:-1]),
        (("samples", 0, 0), "-2/2"),
        (("samples", 1, 1), "0"),
        (("samples", -1, 2), "24"),
    ]:
        row = deepcopy(original)
        target = row
        for key in path[:-1]:
            target = target[key]
        target[path[-1]] = replacement
        reject(check_row, n, row)
        killed += 1
    return killed


def main():
    source = Path(__file__).resolve().parent / "data" / "kernel.jsonl"
    lines = source.read_bytes().splitlines(keepends=True)
    verify(lines)
    killed = mutation_tests(lines)
    print(f"kernel PASS rows={len(lines)} samples={len(lines) * len(GRID)} "
          f"dark={sum(n - 1 for n in COUNTS)} secondary={sum(n - 2 for n in COUNTS)} "
          f"dft_bins={sum(COUNTS)} mutations={killed}/{killed}")


if __name__ == "__main__":
    main()
