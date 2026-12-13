"""Replay the two drift witnesses using only integer and rational arithmetic."""

import json
from fractions import Fraction as Q
from pathlib import Path


def nearest(x, precision):
    """Round a nonzero normal number to a p-bit significand, ties to even."""
    magnitude = abs(Q(x))
    exponent = magnitude.numerator.bit_length() - magnitude.denominator.bit_length()
    if magnitude < Q(2) ** exponent:
        exponent -= 1
    limit = {24: 127, 53: 1023}[precision]
    if not magnitude or not 1 - limit <= exponent < limit:
        raise ValueError("outside normal replay range")
    step = Q(2) ** (exponent + 1 - precision)
    whole, remainder = divmod(magnitude, step)
    if 2 * remainder > step or (2 * remainder == step and whole % 2):
        whole += 1
    return whole * step if x > 0 else -whole * step


def verify(row, width):
    def rnd(x):
        return nearest(x, {32: 24, 64: 53}[width])

    # The three outgoing rate constants apply to both edges from each species.
    high, low, dt = Q(10**9), Q(1, 10**9), Q(1, 3_000_000_000)
    a, b, c = 4, 2, 1
    ab = (high * a - b) * dt
    bc = (b - low * c) * dt
    ca = (low * c - high * a) * dt
    exact = [a + ca - ab, b + ab - bc, c + bc - ca]
    product = high * (1 / low) * (low / high)
    if product != 1 or sum(exact) != 7 or min(exact) <= 0:
        raise ValueError("invalid exact baseline")

    fast, slow, h = rnd(high), rnd(low), rnd(dt)
    x, y, z = rnd(fast * a), rnd(b), rnd(slow * c)
    u, v, w = (rnd(h * rnd(delta)) for delta in (x - y, y - z, z - x))
    state = [rnd(a + rnd(w - u)), rnd(b + rnd(u - v)), rnd(c + rnd(v - w))]
    gamma = rnd(rnd(fast * rnd(1 / slow)) * rnd(slow / fast))
    total = rnd(rnd(state[0] + state[1]) + state[2])
    if min(state) <= 0 or total == 7 or sum(state) == 7 or gamma == 1:
        raise ValueError("missing positive-state drift")

    expected = {
        "bits": width,
        "c0": [a, b, c],
        "dt": str(dt),
        "forward": [str(high), "1", str(low)],
        "backward": ["1", str(low), str(high)],
        "exact_extent": list(map(str, (ab, bc, ca))),
        "exact_c": list(map(str, exact)),
        "exact_gamma": str(product),
        "extent": list(map(str, (u, v, w))),
        "c": list(map(str, state)),
        "stored_mass_error": str(sum(state) - 7),
        "summed_mass_error": str(total - 7),
        "gamma_error": str(gamma - 1),
    }
    if json.dumps(row, sort_keys=True) != json.dumps(expected, sort_keys=True):
        raise ValueError("incorrect drift witness")


def main():
    path = Path(__file__).resolve().parent / "data" / "drift.jsonl"
    rows = path.read_text(encoding="ascii").splitlines()
    rejected = 0
    for width, line in zip((32, 64), rows, strict=True):
        row = json.loads(line)
        if line != json.dumps(row, sort_keys=True, separators=(",", ":")):
            raise ValueError("noncanonical drift record")
        verify(row, width)
        for key, value in row.items():
            # Corrupt each scalar or vector coordinate independently.
            for index in range(len(value) if isinstance(value, list) else 1):
                bad = row.copy()
                if isinstance(value, list):
                    bad[key] = value.copy()
                    bad[key][index] = 0 if key == "c0" else "0"
                else:
                    bad[key] = 0 if key == "bits" else "0"
                try:
                    verify(bad, width)
                except ValueError:
                    rejected += 1
                else:
                    raise RuntimeError(f"undetected {width}-bit drift corruption in {key}")
    print(f"drift: 2 precisions, 4 witnesses, {rejected} mutations rejected")


if __name__ == "__main__":
    main()
