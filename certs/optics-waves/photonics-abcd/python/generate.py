"""Build deterministic test vectors or check that tracked bytes are current."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

import bragg
import cavity
from core import Q, check
import fresnel
import polar

DATA = Path(__file__).resolve().parents[1] / "data"


def corpus():
    for module in (fresnel, bragg, cavity, polar):
        yield from module.records()


def sweep():
    for i in range(10000):
        yield ("SWEEP", i, *bragg.point(i), *cavity.point(i))


def generate(verify_only):
    for name, rows in (("certificates", corpus()), ("sweep", sweep())):
        count = 0
        with (DATA / (name + ".txt")).open("rb" if verify_only else "wb") as stream:
            for tag, *values in rows:
                check(all(isinstance(x, (Q, int)) for x in values), "inexact generator")
                row = " ".join([tag, *map(str, values)]) + "\n"
                encoded = row.encode("ascii")
                if verify_only:
                    check(stream.readline() == encoded, f"{name} mismatch at {count+1}")
                else:
                    stream.write(encoded)
                count += 1
            if verify_only:
                check(not stream.read(1), f"trailing data in {name}")
        print(name, count)


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--check"]), "usage: generate.py [--check]")
    generate(bool(sys.argv[1:]))
