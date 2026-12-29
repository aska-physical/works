"""Record a stiff Euler step and a Wegscheider product in two precisions."""

import argparse
import json
import struct
from fractions import Fraction
from math import prod
from pathlib import Path


def triangle(bits):
    binary = struct.Struct(">f" if bits == 32 else ">d")

    def fp(x):
        # Round each input and the result of every arithmetic operation.
        return binary.unpack(binary.pack(float(x)))[0]

    c = [4, 2, 1]
    h = Fraction(1, 3 * 10**9)
    forward = [10**9, 1, Fraction(1, 10**9)]
    backward = forward[1:] + forward[:1]
    pairs = list(zip(forward, backward, c, c[1:] + c[:1]))
    exact = [h * (a * u - b * v) for a, b, u, v in pairs]
    extent = []
    gamma = 1
    for a, b, u, v in pairs:
        net = fp(fp(fp(a) * u) - fp(fp(b) * v))
        extent.append(fp(fp(h) * net))
        gamma = fp(gamma * fp(fp(a) / fp(b)))

    state = [fp(x + fp(extent[i - 1] - extent[i])) for i, x in enumerate(c)]
    total = fp(fp(state[0] + state[1]) + state[2])
    return {
        "bits": bits,
        "c0": c,
        "dt": str(h),
        "forward": list(map(str, forward)),
        "backward": list(map(str, backward)),
        "exact_extent": list(map(str, exact)),
        "exact_c": [str(x + exact[i - 1] - exact[i]) for i, x in enumerate(c)],
        "exact_gamma": str(prod(Fraction(a, b) for a, b in zip(forward, backward))),
        "extent": [str(Fraction(x)) for x in extent],
        "c": [str(Fraction(x)) for x in state],
        "stored_mass_error": str(sum(map(Fraction, state)) - sum(c)),
        "summed_mass_error": str(Fraction(total) - sum(c)),
        "gamma_error": str(Fraction(gamma) - 1),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = Path(__file__).resolve().parent / "data" / "drift.jsonl"
    content = b"".join(
        (json.dumps(triangle(bits), sort_keys=True, separators=(",", ":")) + "\n").encode()
        for bits in (32, 64)
    )
    if args.check:
        if path.read_bytes() != content:
            raise SystemExit("drift.jsonl differs from regenerated records")
    else:
        path.write_bytes(content)


if __name__ == "__main__":
    main()
