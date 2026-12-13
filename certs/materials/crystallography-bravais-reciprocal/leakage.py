"""Record a specified binary32 evaluation of nominally forbidden reflections."""

import json
import math
from pathlib import Path
import struct
import sys


def single(x):
    return struct.unpack(">f", struct.pack(">f", x))[0]


def bits(x):
    return struct.pack(">f", x).hex()


def evaluate(name, hkl, sites):
    real = imag = 0
    for site in sites:
        m = sum(x * y for x, y in zip(hkl, site))
        angle = single(single(math.pi / 2) * m)
        real = single(real + single(math.cos(angle)))
        imag = single(imag + single(math.sin(angle)))
    intensity = single(single(real * real) + single(imag * imag))
    return dict(name=name, hkl=hkl, real=bits(real), imag=bits(imag),
                intensity=bits(intensity))


def main(directory):
    origin = (0, 0, 0)
    bcc = [origin, (2, 2, 2)]
    fcc = [origin, (0, 2, 2), (2, 0, 2), (2, 2, 0)]
    diamond = fcc + [tuple(x + 1 for x in site) for site in fcc]
    cases = [
        evaluate("bcc", (999999, 1000000, 1000000), bcc),
        evaluate("fcc", (999999, 1000000, 1000000), fcc),
        evaluate("diamond", (999998, 1000000, 1000000), diamond),
    ]
    with (directory / "leakage.jsonl").open("w", encoding="ascii") as out:
        for case in cases:
            print(json.dumps(case, sort_keys=True, separators=(",", ":")), file=out)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
