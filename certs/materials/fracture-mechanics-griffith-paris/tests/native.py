"""Check every output word against rational arithmetic, then seed C faults."""

import shutil
import subprocess
import tempfile
from fractions import Fraction
from pathlib import Path
from random import Random
from struct import Struct
from typing import NamedTuple

ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT / "build" / "native"
INPUT = Struct("<9I")
OUTPUT = Struct("<11I")
MODES = ("scalar", "avx2", "avx512", "compare")
PI_BOUNDS = (Fraction(333, 106), Fraction(355, 113))
COUNT = 16_387


class Inspection(NamedTuple):
    a: int
    ac: int
    t: int
    stress: int
    span: int
    strength: int
    toughness2: int
    griffith: int
    strain: int


def status(k2_over_pi, limit):
    return sum(pi * k2_over_pi < limit for pi in PI_BOUNDS)


def expected(row):
    a, ac, t, stress, span, strength, limit, griffith, strain = row
    k2_over_pi = stress**2 * a
    wall = stress**2 * t
    plastic = Fraction(k2_over_pi, (6 if strain else 2) * strength**2 * a)
    paris = (Fraction(1, a) - Fraction(1, ac)) / (Fraction(1, 10**7) * span**4)

    # Reconstruct the unreduced wire numerators from the physical ratios.
    plastic_den = (6 if strain else 2) * strength**2
    life_den = span**4 * a * ac
    plastic_num = 10 * plastic * plastic_den
    life_num = paris * life_den
    if plastic_num.denominator != 1 or life_num.denominator != 1:
        raise ArithmeticError("non-integral wire value")
    return OUTPUT.pack(
        k2_over_pi, limit, status(k2_over_pi, limit), status(k2_over_pi, griffith),
        plastic_num.numerator, plastic_den, life_num.numerator, life_den,
        wall, status(wall, limit), plastic <= Fraction(1, 10),
    )


def sample():
    rows = [
        Inspection(1, 1, 1, 1, 1, 1, 1, 1, 0),
        Inspection(255, 255, 255, 200, 16, 255, 38_000_000, 38_000_000, 1),
        Inspection(1, 255, 255, 200, 16, 255, 20_000_000, 1, 1),
        Inspection(254, 255, 1, 200, 16, 255, 1, 20_000_000, 0),
    ]
    # Equality at each rational endpoint, including comparisons above 2**31.
    for length, bound in ((106, 333), (113, 355), (212, 666), (226, 710)):
        for stress in (1, 200):
            for offset in (-1, 0, 1):
                centre = bound * stress**2
                rows.append(Inspection(length, 255, length, stress, 1, 2,
                                       centre + offset, centre - offset, 0))
    # The same stress can cross the zone limit when the constraint changes.
    rows.extend(Inspection(7, 11, 17, 3, 2, 5, 200, 197, strain) for strain in (0, 1))
    rng = Random(314159)
    while len(rows) < COUNT:
        a = rng.randint(1, 255)
        s = rng.randint(1, 200)
        rows.append(Inspection(
            a, rng.randint(a, 255), rng.randint(1, 255), s, rng.randint(1, min(s, 16)),
            rng.randint(1, 255), rng.randint(1, 38_000_000), rng.randint(1, 38_000_000),
            rng.randrange(2),
        ))
    return b"".join(INPUT.pack(*row) for row in rows), b"".join(map(expected, rows))


def invalid_batches(payload):
    yield b""
    yield payload[:1]
    yield payload[:INPUT.size - 1]
    # A late error must also suppress output for an earlier complete block.
    prefix = payload[:4099 * INPUT.size]
    yield prefix + b"\x00"
    good = Inspection(2, 5, 3, 32, 4, 5, 20, 40, 0)
    maxima = (255, 255, 255, 200, 16, 255, 38_000_000, 38_000_000, 1)
    for field, maximum in zip(Inspection._fields, maxima, strict=True):
        values = [maximum + 1, 2**32 - 1]
        if field != "strain":
            values.append(0)
        for bad in values:
            yield prefix + INPUT.pack(*good._replace(**{field: bad}))
    yield prefix + INPUT.pack(*good._replace(a=6))
    yield prefix + INPUT.pack(*good._replace(stress=8, span=9))


def invoke(executable, mode, data, status_code=0, diagnostic=b""):
    result = subprocess.run([executable, mode], input=data, capture_output=True,
                            timeout=30, check=False)
    if mode == "compare" and not status_code:
        count = len(data) // INPUT.size
        diagnostic = f"records={count} scalar/AVX2/AVX-512F differing_bits=0\n".encode()
    if result.returncode != status_code or result.stderr != diagnostic:
        raise RuntimeError(f"{executable.name} {mode} returned {result.returncode}, "
                           f"expected {status_code} and {diagnostic!r}, got {result.stderr!r}")
    return result.stdout


def check_output(executable, mode, data, oracle):
    actual = invoke(executable, mode, data)
    if len(actual) != len(oracle):
        raise ValueError(f"{mode} returned {len(actual)} bytes instead of {len(oracle)}")
    if actual != oracle:
        first = next(i for i, pair in enumerate(zip(actual, oracle)) if pair[0] != pair[1])
        row = first // OUTPUT.size
        offset = row * OUTPUT.size
        raise ValueError(f"{mode} disagrees on row {row}, "
                         f"{INPUT.unpack_from(data, row * INPUT.size)}: "
                         f"{OUTPUT.unpack_from(actual, offset)} vs "
                         f"{OUTPUT.unpack_from(oracle, offset)}")


def verify(executable, data, oracle):
    for mode in MODES:
        check_output(executable, mode, data, oracle)
    # Each possible vector remainder, with and without a preceding full vector.
    for n in range(1, 32):
        check_output(executable, "compare", data[:n * INPUT.size], oracle[:n * OUTPUT.size])
    invalid = list(invalid_batches(data))
    for i, batch in enumerate(invalid):
        if invoke(executable, "compare", batch, 2, b"invalid inspection stream\n"):
            raise ValueError(f"partial output on invalid batch {i}")
    print(f"{executable.name}: {COUNT} records, 0 differing bits against rational oracle "
          f"on all paths, 31 short batches, {len(invalid)} invalid batches rejected")


# Each substitution changes one expression in a fresh copy of its source.
# A shared expression counts as one fault and must be detected on both ISAs.
MUTANTS = (
    ("scalar.c", "s * s * a", "s * a"),
    ("scalar.c", "q < 113u", "q <= 113u"),
    ("scalar.c", "status(q, in->col[GRIFFITH]", "status(w, in->col[GRIFFITH]"),
    ("scalar.c", "2u + 4u", "2u + 2u"),
    ("scalar.c", "d * d * d * d", "d * d * d"),
    ("scalar.c", "in->col[T][i]", "in->col[A][i]"),
    ("avx2.c", "constant(INT32_MIN)", "constant(0)"),
    ("avx512.c", "_mm512_cmplt_epu32_mask", "_mm512_cmple_epu32_mask"),
    ("vector.h", "constant(10)", "constant(9)"),
    ("vector.h", "sub(ac, a)", "add(ac, a)"),
    ("vector.h", "mul(d2, d2)", "mul(d2, d)"),
    ("vector.h", "status(w, capacity)", "status(q, capacity)"),
)


def check_mutant(executable, data, oracle, name):
    # Use a full block with no scalar tails so that only the intended paths
    # change. Check the native bit counter independently even on a mismatch.
    targets = ("avx2", "avx512") if name == "vector.h" else (Path(name).stem,)
    words = {}
    for mode in ("scalar", "avx2", "avx512"):
        actual = invoke(executable, mode, data)
        if len(actual) != len(oracle):
            raise ValueError(f"wrong output size under mutation in {mode}")
        if (actual != oracle) != (mode in targets):
            raise ValueError(f"unexpected mutation response on {mode}")
        words[mode] = int.from_bytes(actual, "little")
    bits2 = (words["scalar"] ^ words["avx2"]).bit_count()
    bits512 = (words["scalar"] ^ words["avx512"]).bit_count()
    report = f"offset=0 differing_bits={bits2}/{bits512}\n".encode()
    if invoke(executable, "compare", data, 1, report):
        raise ValueError("comparison released a corrupted block")


def mutations(data, oracle):
    data, oracle = data[:4096 * INPUT.size], oracle[:4096 * OUTPUT.size]
    with tempfile.TemporaryDirectory(dir=BIN) as tmp:
        source = Path(tmp) / "native"
        shutil.copytree(ROOT / "native", source)
        executable = Path(tmp) / "objects" / "verify"
        build = ["make", "-s", "-C", source, "BUILD=../objects", "all"]
        subprocess.run(build, check=True)
        check_output(executable, "compare", data, oracle)
        for name, before, after in MUTANTS:
            path = source / name
            original = path.read_text(encoding="utf-8")
            if original.count(before) != 1:
                raise ValueError(f"mutation site ambiguous or missing: {name} {before}")
            path.write_text(original.replace(before, after), encoding="utf-8")
            subprocess.run(build, check=True)
            try:
                check_mutant(executable, data, oracle, name)
            except (ValueError, RuntimeError) as exc:
                raise ValueError(f"mutation failed: {name} {before} -> {after}") from exc
            path.write_text(original, encoding="utf-8")
        subprocess.run(build, check=True)
        check_output(executable, "compare", data, oracle)
    print(f"Native mutations killed: {len(MUTANTS)}/{len(MUTANTS)} (100%)")


def main():
    data, oracle = sample()
    for name in ("verify", "sanitised"):
        verify(BIN / name, data, oracle)
    mutations(data, oracle)


if __name__ == "__main__":
    main()
