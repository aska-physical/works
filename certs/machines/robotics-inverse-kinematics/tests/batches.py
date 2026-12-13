"""Bitwise native checks and timings, using only the standard library."""

import argparse
import ctypes as ct
import subprocess
from fractions import Fraction
from pathlib import Path
from statistics import median
from time import perf_counter_ns

LIBRARY = Path(__file__).resolve().parents[1] / "build" / "libkinematics.so"
WORD = ct.c_int64
ISA = ("auto", "scalar", "avx2", "avx512f")
LIMIT = 10**9
CIRCLE = (
    (5, 0), (4, 3), (3, 4), (0, 5), (-3, 4), (-4, 3),
    (-5, 0), (-4, -3), (-3, -4), (0, -5), (3, -4), (4, -3),
)
SIZES = (1, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 32, 33, 63, 64, 65, 129, 263)


def library():
    if not LIBRARY.is_file():
        subprocess.run(["make", "-s", "build/libkinematics.so"], cwd=LIBRARY.parents[1], check=True)
    lib = ct.CDLL(str(LIBRARY))
    lib.kin_supported.argtypes = [ct.c_int]
    lib.kin_supported.restype = ct.c_int
    lib.kin_run.argtypes = [ct.c_int, ct.c_size_t, ct.c_size_t] + [ct.POINTER(WORD)] * 5
    lib.kin_run.restype = ct.c_int
    if not lib.kin_supported(0) or not lib.kin_supported(1) or lib.kin_supported(4):
        raise RuntimeError("Unexpected dispatch capabilities")
    return lib


def frame_order(i):
    return ((0, 1, 2, 3), (1, 2, 0, 3), (2, 0, 1, 3))[(i // 5) % 3]


def link(i, k):
    """DH transform, with selected samples expressed in permuted axes."""
    if i < 2:
        # Translation alone reaches ±12 * 5**12 before the final scaling.
        t = 5 if i == 0 else -5
        return ((5, 0, 0, t), (0, 5, 0, t), (0, 0, 5, t), (0, 0, 0, 5))
    c, s = CIRCLE[(i * (2 * k + 1) + 5 * k) % len(CIRCLE)]
    twist = 1 if (i + k) % 2 else -1
    offset = (3 * i + 7 * k) % 11 - 5
    rows = (
        (c, 0, s * twist, c),
        (s, 0, -c * twist, s),
        (0, 5 * twist, 0, offset),
        (0, 0, 0, 5),
    )
    order = frame_order(i)
    return tuple(tuple(rows[r][col] for col in order) for r in order)


def geometric(frames, axis):
    """Quantize the linear and angular velocities of six revolute joints once."""
    x, y, z = (Fraction(row[3], 5**6) for row in frames[-1][:3])
    columns = []
    for k, frame in enumerate(frames[:-1]):
        a, b, c = (Fraction(row[axis], 5**k) for row in frame[:3])
        u, v, w = (Fraction(row[3], 5**k) for row in frame[:3])
        columns.append((
            b * (z - w) - c * (y - v),
            c * (x - u) - a * (z - w),
            a * (y - v) - b * (x - u),
            a, b, c,
        ))
    return tuple(round(value * 65536) for row in zip(*columns) for value in row)


def dense(i, field):
    # The first lanes exercise the signed extrema of the six-product sum.
    if i < 2:
        return LIMIT
    return ((i + 17) * (field + 3) * 32452843) % (2 * LIMIT + 1) - LIMIT


def sample(i, depth):
    """Independent oracle. Keep all four homogeneous rows at every step."""
    links = tuple(link(i, k) for k in range(depth))
    frames = [((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))]
    for transform in links:
        frames.append(tuple(
            tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*transform))
            for row in frames[-1]
        ))
    pose = tuple(value for row in frames[-1][:3] for value in row)
    if depth == 6:
        jac = geometric(frames, frame_order(i).index(2))
    else:
        jac = tuple(dense(i, k) for k in range(36))
    force = tuple(-LIMIT if i == 1 else dense(i, k + 36) for k in range(6))
    tau = tuple(sum(x * y for x, y in zip(jac[j::6], force)) for j in range(6))
    packed = tuple(value for matrix in links for row in matrix[:3] for value in row)
    return packed, jac, force, pose, tau


def pack(rows):
    values = [v for column in zip(*rows, strict=True) for v in column]
    if any(not -(1 << 63) <= v < 1 << 63 for v in values):
        raise OverflowError("Oracle result does not fit int64")
    return (WORD * len(values))(*values)


def fixture(n, depth):
    # Vary the interior lanes between batch sizes, preserving the two extrema.
    offset = n * (n - 1) // 2
    examples = (sample(i if i < 2 else i + offset, depth) for i in range(n))
    return tuple(pack(rows) for rows in zip(*examples))


def outputs(n):
    pose, tau = (WORD * (12 * n))(), (WORD * (6 * n))()
    # A byte pattern beyond the maximum valid torque catches missed zero stores.
    for output in (pose, tau):
        ct.memset(output, 0x7f, ct.sizeof(output))
    return pose, tau


def checked(lib, isa, n, depth, arrays):
    links, jac, force, expected_pose, expected_tau = arrays
    pose, tau = outputs(n)
    args = (isa, n, depth, links if depth else None, jac, force, pose, tau)
    status = lib.kin_run(*args)
    if status:
        raise RuntimeError(f"{ISA[isa]} n={n} depth={depth} returned {status}")
    for name, actual, expected in (("pose", pose, expected_pose), ("torque", tau, expected_tau)):
        if bytes(actual) != bytes(expected):
            j = next(k for k, value in enumerate(actual) if value != expected[k])
            raise ArithmeticError(
                f"{ISA[isa]} n={n} depth={depth} {name} field={j // n} "
                f"lane={j % n} got {actual[j]}, expected {expected[j]}"
            )
    return args


def invalid_inputs(lib, modes):
    n, depth = 9, 2
    links, jac, force = fixture(n, depth)[:3]
    pose, tau = outputs(n)
    args = [0, n, depth, links, jac, force, pose, tau]
    count = 0

    def reject(code, candidate):
        nonlocal count
        before = tuple(map(bytes, args[3:]))
        status = lib.kin_run(*candidate)
        if status != code or tuple(map(bytes, args[3:])) != before:
            raise RuntimeError(f"Expected {code} with unchanged outputs, got {status}")
        count += 1

    for index, value in [(1, 0), (1, ct.c_size_t(-1).value), (2, 14)] + [
        (k, None) for k in range(3, 8)
    ]:
        candidate = args.copy()
        candidate[index] = value
        reject(-1, candidate)

    for index, alias in ((6, links), (6, jac), (7, force), (7, ct.byref(pose, 8))):
        candidate = args.copy()
        candidate[index] = ct.cast(alias, ct.POINTER(WORD))
        reject(-1, candidate)

    for isa in (-1, 2, 3, 4):
        if not lib.kin_supported(isa):
            reject(-2, [isa, *args[1:]])

    for isa in modes:
        args[0] = isa
        for data, bound in ((links, 5), (jac, LIMIT), (force, LIMIT)):
            for index in (0, -1):  # Check both ends of the buffer.
                original = data[index]
                for bad in (bound + 1, -bound - 1, 2**63 - 1, -(2**63)):
                    data[index] = bad
                    reject(-3, args)
                data[index] = original

        # Reflection, duplicate rows and a non-unit row within component bounds.
        first = tuple(links[k * n] for k in range(3))
        second = tuple(links[k * n] for k in range(4, 7))
        for row in (tuple(-x for x in first), second, (1, 1, 1)):
            for k, value in enumerate(row):
                links[k * n] = value
            reject(-3, args)
        for k, value in enumerate(first):
            links[k * n] = value
    return count


def verify(lib):
    modes = [i for i in range(len(ISA)) if lib.kin_supported(i)]
    batches = chains = 0
    for depth in range(14):
        for n in SIZES:
            arrays = fixture(n, depth)
            originals = tuple(map(bytes, arrays[:3]))
            for isa in modes:
                checked(lib, isa, n, depth, arrays)
                if originals != tuple(map(bytes, arrays[:3])):
                    raise RuntimeError(f"{ISA[isa]} modified an input")
            batches += 1
            chains += n
    rejected = invalid_inputs(lib, modes)
    print(f"dispatch={','.join(ISA[i] for i in modes)} batches={batches} chains={chains} "
          f"int64_comparisons={18 * chains * len(modes)} differing_bits=0 rejected={rejected}")


def timed(run, args, repeats):
    start = perf_counter_ns()
    for _ in range(repeats):
        if run(*args):
            raise RuntimeError("Batch failed during timing")
    return perf_counter_ns() - start


def benchmark(lib):
    modes = [i for i in range(1, len(ISA)) if lib.kin_supported(i)]
    n = 4096
    for depth in (1, 6, 13):
        arrays = fixture(n, depth)
        calls = {i: checked(lib, i, n, depth, arrays) for i in modes}
        samples = {i: [] for i in modes}
        # Calibrate to about 25 ms per sample. Rotate order between rounds.
        repeats = {i: max(1, 100_000_000 // timed(lib.kin_run, calls[i], 4)) for i in modes}
        for r in range(7):
            start = r % len(modes)
            for i in modes[start:] + modes[:start]:
                elapsed = timed(lib.kin_run, calls[i], repeats[i])
                samples[i].append(elapsed / repeats[i])
        times = {i: median(samples[i]) for i in modes}
        for i in modes:
            print(f"n={n} depth={depth:2d} {ISA[i]:8s} "
                  f"{1000 * n / times[i]:7.3f} M chains/s  {times[1] / times[i]:.3f}x")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bench", action="store_true", help="time validated native calls")
    options = parser.parse_args()
    (benchmark if options.bench else verify)(library())
