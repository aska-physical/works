"""Verify equations first, then check the complete canonical evidence."""

import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import binary32
import check_laws
import generate
import shear


CHECK = {"binary32": binary32.verify, "contact": check_laws.contact,
         "service": check_laws.service, "shear": shear.verify}


def reject_number(token):
    raise ValueError("non-integer JSON number " + token)


def unique(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("duplicate JSON key")
    return result


def read(path):
    return json.loads(path.read_bytes().decode("utf-8"), object_pairs_hook=unique,
                      parse_constant=reject_number, parse_float=reject_number)


def main():
    directory = ROOT / "certificates"
    if set(directory.iterdir()) != {directory / (name + ".json") for name in CHECK}:
        raise ValueError("wrong certificate inventory")
    counts = {"theorems": 0, "counterexamples": 0}
    generated = dict(generate.generate())
    if generated.keys() != CHECK.keys():
        raise ValueError("missing or unrecognised generator")
    for name, check in CHECK.items():
        path = directory / (name + ".json")
        section = read(path)
        check(section)
        if path.read_bytes() != generate.encode(generated[name]):
            raise ValueError("non-canonical evidence in " + name)
        for kind in counts:
            counts[kind] += len(section[kind])
    print("Verified " + ", ".join(f"{count} {kind}" for kind, count in counts.items()))


if __name__ == "__main__":
    main()
