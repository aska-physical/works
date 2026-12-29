"""Verify every witness before accepting the frozen corpus."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exact import Q, check
import linkages
import motors
import singular

EXPECTED = "62b70f8d2dcb006f986db0f9c0285858cb2bf1d91b9b7997a11ac4c7e3717735"
COUNTS = dict(group=6, screw=21, line=4, ball=7, lie=4, planar=7,
              bennett=16, broken=1, arm=9, platform=4)
NUMBER = re.compile(r"(?:0|-?[1-9][0-9]{0,38}(?:/[1-9][0-9]{0,38})?)")


def number(token):
    check(NUMBER.fullmatch(token), "number syntax")
    value = Q(token)
    check(str(value) == token, "noncanonical number")
    check(max(abs(value.numerator), value.denominator) < 2**127, "number range")
    return value


def record(raw):
    check(len(raw) <= 4096 and raw.endswith(b"\n"), "line framing")
    tag, *fields = raw[:-1].decode("ascii").split(" ")
    check(tag in COUNTS and 0 < len(fields) <= 68, "record header")
    x = tuple(map(number, fields))
    if tag in ("arm", "platform"):
        singular.verify(tag, x)
    elif tag in ("planar", "bennett", "broken"):
        linkages.verify(tag, x)
    else:
        motors.verify(tag, x)
    return tag, x[0]


def verify(stream):
    counts, samples, digest = Counter(), set(), sha256()
    while raw := stream.readline(4097):
        tag, first = record(raw)
        counts[tag] += 1
        check(counts[tag] <= COUNTS[tag], "excess records")
        if tag == "bennett":
            check(first not in samples, "repeated Bennett parameter")
            samples.add(first)
        digest.update(raw)
    check(counts == COUNTS, "record coverage")
    motors.identities()
    check(digest.hexdigest() == EXPECTED, "corpus fingerprint")
    return digest.hexdigest()


if __name__ == "__main__":
    try:
        check(len(sys.argv) == 2, "usage: verify.py FILE")
        with open(sys.argv[1], "rb") as source:
            print(verify(source))
    except (ValueError, ArithmeticError, OSError) as error:
        print(f"reject: {error}", file=sys.stderr)
        sys.exit(1)
