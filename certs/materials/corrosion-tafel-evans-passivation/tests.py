"""Domain, unit, boundary, rounding and malformed-input checks."""

from fractions import Fraction as Q
from itertools import islice, product
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import binary32
import corrosion as law
import native_oracle
import verify


def check(ok, message):
    if not ok:
        raise ValueError(message)


def rejects(error, function, *args):
    try:
        function(*args)
    except error:
        return
    raise ValueError("unexpected acceptance in " + function.__name__)


def domains():
    for function, count in ((law.tafel, 4), (law.faraday, 5),
                            (law.limiting, 3), (law.protection, 5)):
        for position in range(count):
            for invalid in (0, -1, True, "1"):
                args = [1] * count
                args[position] = invalid
                error = ValueError if type(invalid) is int else TypeError
                rejects(error, function, *args)
    rejects(TypeError, law.faraday, 1, 1, 1, Q(3, 2), 1)
    rejects(ValueError, law.protection, 1, 1, 1, Q(1001, 1000), 1)
    rejects(ValueError, law.decade, -300, -360, 120)
    rejects(ValueError, law.decade, -300, -360, 0)
    rejects(TypeError, law.window, -1, True, 1)
    rejects(TypeError, law.hydrogen, "-1", 1)


def boundaries():
    samples = (Q(1, 19), Q(2, 3), Q(1), Q(13, 7), Q(100))
    for x, y, z in product(samples, repeat=3):
        ia, ic = law.tafel(x, y, z, 1/z)
        check(ia / x == ic / y == z, "reciprocal factors")
        current, rate = law.limiting(x, y, z)
        check(rate * z == current == x * y, "area ratio")
        needed, life = law.protection(x, y, z, Q(7, 10), 3)
        check(needed * life == 3*y, "capacity inversion")
    for lo, e, hi in product(range(-2, 3), repeat=3):
        state = law.window(lo, e, hi)
        check((state == "passive") == (lo < e < hi), "open interval")
        check((state == "pitting") == (hi <= e), "breakdown precedence")
        check((law.hydrogen(e, hi) == "overprotection") == (e < hi),
              "cathodic sign")
    check(law.window(-1, 1, 1, 1) == "pitting", "simultaneous threshold tie")
    for word in (0x3f7ffffe, 0x3f7fffff, 0x3f800000, 0x3f800001, 0x40000001):
        mid = (binary32._decode(word) + binary32._decode(word + 1)) / 2
        even = word + (word & 1)
        check(binary32._round(mid) == even and
              binary32._round(-mid) == (even | binary32.SIGN), "ties to even")


def units():
    # Decode native words and cross-check the public functions on a subset.
    for row in islice(native_oracle.designs(), 257):
        limit, ac, aa, m, n, rho, pp, e, pit, mass, cap, u, load = row
        amps, ia = law.limiting(Q(limit, 100), Q(ac, 10000), Q(aa, 10000))
        kg_s, depth = law.faraday(amps, Q(aa, 10000), Q(m, 10000), n, rho)
        _, hours = law.protection(Q(load, 1000), 1, cap, Q(u, 1000), mass)
        a, b, loss, charge, div, state, time, demand = native_oracle.expected(row)
        check(ia == Q(a, 100*b), "native current units")
        check(kg_s * law.FARADAY == Q(loss, charge * 10**10), "native mass units")
        check(depth * law.FARADAY == Q(loss, div * 10**6), "native penetration units")
        check(hours == Q(time, demand), "native time units")
        check(law.window(pp, e, pit) == ("at or below passivation", "passive", "pitting")[state],
              "native potential signs")


def formats():
    for token in (b"1.0", b"1e1", b"NaN", b"-Infinity", b"Infinity"):
        rejects(ValueError, verify.decode, b'{\n  "x": ' + token + b"\n}\n")
    rejects(ValueError, verify.decode, b'{"a":0,"a":1}\n')
    rejects(ValueError, verify.decode, b'{"a": 1}\n')
    for name, record in verify.read_all().items():
        rejects(ValueError, verify.validate, name, {**record, "extra": 1})
        rejects(ValueError, verify.validate, name, {})
        rejects(ValueError, verify.validate, name, {**record, "extra": True})
        rejects(ValueError, verify.validate, name, {**record, "extra": None})


if __name__ == "__main__":
    domains()
    boundaries()
    units()
    formats()
    print("Domain, boundary, rounding, unit and format checks passed")
