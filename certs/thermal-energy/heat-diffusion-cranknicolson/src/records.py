"""Generate and verify canonical, self-contained rational heat steps."""

import argparse
from fractions import Fraction as Q
from math import lcm
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "src"))
import heat

MAX_CELLS = 256
MAX_LINE = 41 * (6 + 2 * MAX_CELLS)
MAX_INT = (1 << 63) - 1
SCALE_LIMIT = 10**9


def _rational(token):
    if not 1 <= len(token) <= 40:
        raise ValueError("invalid rational length")
    # Split explicitly: Fraction(text) also accepts decimal exponents.
    p, _, q = token.partition("/")
    den = int(q) if q else 1
    if den < 1:
        raise ValueError("nonpositive denominator")
    value = Q(int(p), den)
    if str(value) != token:
        raise ValueError("noncanonical rational")
    if abs(value.numerator) > MAX_INT or value.denominator > MAX_INT:
        raise ValueError("rational out of range")
    return value


def _scale(values):
    denom = 1
    for x in values:
        denom = lcm(denom, x.denominator)
        if denom > MAX_INT:
            raise ValueError("common denominator too large")
    integers = [x.numerator * (denom // x.denominator) for x in values]
    if any(abs(x) > SCALE_LIMIT for x in integers):
        raise ValueError("scaled value too large")
    return denom, integers


def verify_line(raw):
    """Reject malformed encodings and out-of-domain or false claims."""
    if len(raw) > MAX_LINE + 1 or not raw.endswith(b"\n"):
        raise ValueError("bad record length or terminator")
    method, boundary, w, h, rx, ry, *cells = raw[:-1].decode("ascii").split(" ")
    if not w.isdecimal() or not h.isdecimal() or max(len(w), len(h)) > 3:
        raise ValueError("invalid dimensions")
    width, height = int(w), int(h)
    n = width * height
    if str(width) != w or str(height) != h or not 1 <= n <= MAX_CELLS:
        raise ValueError("noncanonical shape or unsupported grid")
    if len(cells) != 2 * n:
        raise ValueError("wrong field count")
    rates = _rational(rx), _rational(ry)
    if _scale(rates)[0] > SCALE_LIMIT:
        raise ValueError("rate denominator too large")
    states = tuple(map(_rational, cells))
    _, ticks = _scale(states)
    if any(sum(x*x for x in u) > MAX_INT for u in (ticks[:n], ticks[n:])):
        raise ValueError("scaled energy too large")
    heat.certify_step(method, states[:n], states[n:], width, height, boundary, *rates)


def verify_stream(stream):
    count = 0
    while raw := stream.readline(MAX_LINE + 2):
        count += 1
        try:
            verify_line(raw)
        except ValueError as exc:
            raise ValueError(f"invalid record {count}: {exc}") from exc
    if not count:
        raise ValueError("empty certificate file")
    return count


def _line(method, boundary, w, h, rx, ry, u, v):
    tokens = (method, boundary, w, h, rx, ry, *u, *v)
    return (" ".join(map(str, tokens)) + "\n").encode("ascii")


def _initial(n, seed):
    return tuple(Q((11*i*i + 3*seed*i + seed) % 29 - 13, 3) for i in range(n))


def generate():
    """Exercise the CFL boundary, degenerate grids, anisotropy and stiff solves."""
    for boundary in ("neumann", "periodic"):
        for w, h in ((1, 1), (2, 1), (7, 1), (8, 1), (17, 1),
                     (1, 4), (2, 2), (3, 4), (7, 5), (16, 16)):
            if h == 1:
                rates = ((0, 0), (Q(1, 4), 0), (Q(1, 3), 0), (Q(1, 2), 0))
            else:
                rates = ((0, Q(1, 2)), (Q(1, 8), Q(1, 8)), (Q(1, 3), Q(1, 6)),
                         (Q(1, 10), Q(1, 5)), (Q(1, 4), Q(1, 4)))
            for seed, (rx, ry) in enumerate(rates, start=1):
                u = _initial(w*h, seed)
                seen = set()
                for _ in range(4):
                    if u in seen:
                        break
                    seen.add(u)
                    v = heat.step("ftcs", u, w, h, boundary, rx, ry)
                    yield _line("ftcs", boundary, w, h, rx, ry, u, v)
                    u = v

    for method in ("be", "cn"):
        for w in (1, 2, 3, 4, 5, 7):
            rates = [Q(1, 4), Q(2, 3), 1, 2]
            if w <= 4:
                rates.append(100)
            for r in rates:
                impulse = tuple(int(j == w // 2) for j in range(w))
                for u in (impulse, _initial(w, 5)):
                    v = heat.step(method, u, w, 1, "neumann", r)
                    yield _line(method, "neumann", w, 1, r, 0, u, v)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", nargs="?", type=Path, help="verify this file")
    parser.add_argument("--emit", action="store_true", help="write generated records to stdout")
    args = parser.parse_args()
    if args.emit:
        if args.file:
            parser.error("--emit does not accept a file")
        for raw in generate():
            verify_line(raw)
            sys.stdout.buffer.write(raw)
        return
    try:
        with (args.file or ROOT / "data/steps.txt").open("rb") as stream:
            print(f"verified {verify_stream(stream)} records")
    except (OSError, ValueError) as exc:
        raise SystemExit(str(exc)) from exc


if __name__ == "__main__":
    main()
