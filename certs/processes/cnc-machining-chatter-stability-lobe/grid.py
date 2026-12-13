"""Build the native oracle and a phase-matched rpm index in the same order."""

from fractions import Fraction as Q
from hashlib import sha256

from dynamics import floor_depth, limit_depth, outward, receptance, speed_bounds


def sign(value):
    return (value > 0) - (value < 0)


def depths(floor, limit):
    points = {0, 1, 4096, 16384, 32768}
    for bound in (floor, limit):
        if bound is not None:
            tick = (bound*8192)//1
            points.update((tick-1, tick, tick+1))
    return sorted(p for p in points if 0 <= p <= 32768)


def samples():
    # 16,384 N/mm, 2,048 N/mm², two active edges on a four-flute tool.
    for u in (*range(129, 225), 1, 64, 127, 128):
        for v in range(33):
            if (u, v) == (128, 0):
                continue
            r, z = Q(u, 128), Q(v, 128)
            real, imag = receptance(r, z, 16384)
            floor = floor_depth(z, 16384, 2048, 2)
            limit = limit_depth(r, z, 16384, 2048, 2)
            den = ((1-r*r)**2 + (2*z*r)**2) * 128**4
            scaled = (real*den, imag*den, den)
            if any(t.denominator != 1 for t in scaled):
                raise ValueError("non-integral receptance")
            rows = []
            for p in depths(floor, limit):
                b = Q(p, 8192)
                margins = sign(floor-b), sign(1+2*4096*b*real)
                rows.append(" ".join(map(str, (u, v, p, *scaled, *margins))) + "\n")
            yield u, v, rows


def build():
    rows = []
    index = ["u\tv\tlobe\trpm_low\trpm_high\tfirst_line\trows\n"]
    matched = 0
    for u, v, block in samples():
        if u > 128 and v:
            n = (u + 3*v) % 5
            lo, hi = outward(speed_bounds(Q(u, 128), Q(v, 128), n, 1000, 4))
            index.append(f"{u}\t{v}\t{n}\t{lo}\t{hi}\t{len(rows)+1}\t{len(block)}\n")
            matched += len(block)
        rows.extend(block)
    grid = "".join(rows).encode("ascii")
    speeds = "".join(index).encode("ascii")
    report = {
        "rows": len(rows), "matched_rows": matched, "speed_intervals": len(index)-1,
        "grid_sha256": sha256(grid).hexdigest(),
        "speeds_sha256": sha256(speeds).hexdigest(),
    }
    return report, grid, speeds
