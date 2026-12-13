"""Generate vortex-entry examples and round-to-nearest binary32 traces."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import struct


def entry_examples():
    # Vortex line energy is an input in SI conventions (energy per length).
    for hc in (F(1), F(7, 4), F(57, 11)):
        for quantum in (F(2, 9), F(3), F(5, 8)):
            for fraction in (F(1, 7), F(4, 5), F(99999, 100000), F(1)):
                field = hc * fraction
                line = field * quantum
                yield dict(hc=hc, phi0=quantum, line=line, lower=field,
                           ratio=fraction, ratio2=fraction**2,
                           gibbs_below=line / 2, gibbs_above=-line / 2)


def binary32_examples():
    for sign in (-1, 1):
        delta = F(sign, 100000)
        # The spacings immediately below and above 1 differ by a factor of two.
        spacing = F(1, 2**(24 if sign < 0 else 23))
        for ic, offset, error in (
            (1, 0, delta), (1, 1024, delta), (1 + delta, 1024, delta),
            (F(1, 2**140), 0, delta), (1, 0, F(sign, 10**8)),
            (1, 0, sign * spacing / 2), (1, 0, sign * spacing * 5 / 8),
        ):
            trace = {}

            def rounded(name, x):
                raw = struct.pack(">f", float(x))
                trace[name] = raw.hex()
                return struct.unpack(">f", raw)[0]

            ratio = 1 + error
            ib = ic * ratio
            total = rounded("total_bits", ib + offset)
            bias = rounded("bias_bits", total - offset)
            critical = rounded("critical_bits", ic)
            value = rounded("ratio_bits", bias / critical)
            square = rounded("square_bits", value * value)
            rounded("margin_bits", 1 - square)
            yield dict(ic=ic, ib=ib, offset=offset, exact=1-ratio**2, **trace)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).parent / "data")
    folder = parser.parse_args().output
    folder.mkdir(parents=True, exist_ok=True)
    for name, rows in (("lower", entry_examples()), ("binary32", binary32_examples())):
        with (folder / f"{name}.jsonl").open("w", encoding="ascii", newline="\n") as out:
            for row in rows:
                record = {k: str(v) for k, v in row.items()}
                print(json.dumps(record, sort_keys=True, separators=(",", ":")), file=out)


if __name__ == "__main__":
    main()
