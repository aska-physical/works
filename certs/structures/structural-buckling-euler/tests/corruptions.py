"""Challenge the public verifier with one changed record at a time."""

from fractions import Fraction
from io import BytesIO
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import certificates as cert


# Six distinct numerical claims per family. Each path ends at a scalar.
TARGETS = {
    "element": ("K.0.2", "K.1.1", "K.3.2", "f.1", "length", "ei"),
    "beam": ("fields.2.w.4", "fields.1.V.0", "fields.0.M.1",
             "residual.0", "dU_df_free.1", "U_continuum"),
    "betti": ("forward", "reverse", "p", "q", "point_node", "ei"),
    "mechanism": ("v.0", "v.3", "v.4", "Kv.2", "Kv.5", "nodes.1"),
    "asymmetry": ("forged.0.1", "f1.0", "u1.1", "u2.0", "forward", "reverse"),
    "effective_lengths": ("nominal_ratios.2", "nominal_k_squared.0",
                          "continuum.fixed-pinned.0", "continuum.fixed-fixed.1",
                          "sine.lower_polynomial.5", "fixed_pin.variations.1"),
    "buckling": ("pivots_below.0", "pivots_above.-1", "characteristic.1",
                 "variations.2", "trial.0", "rayleigh"),
    "locking": ("stiffness_ratio", "tip_force_full", "tip_force_reduced",
                "tip_moment_full.0", "tip_moment_reduced.1", "reduced_thin_limit"),
    "binary32": ("entries.1", "condition_inf", "pivot", "rounded_entries.2",
                 "rounded_pivot", "tip"),
    "kernel": ("Ax.2", "Bx.3", "numerator", "denominator", "margin", "energy"),
}


def change(line, path):
    obj = row = json.loads(line)
    keys = [int(k) if k.lstrip("-").isdigit() else k for k in path.split(".")]
    for k in keys[:-1]:
        obj = obj[k]
    key = keys[-1]
    old = obj[key]
    if type(old) is int:
        obj[key] = old ^ 1
    else:
        x = Fraction(old)
        obj[key] = -x if x else Fraction(1, 2**40)
    return cert.encode(row)


def attacks(line):
    row = json.loads(line)
    for path in TARGETS[row["kind"]]:
        yield path, change(line, path)
    # Duplicate a key with its correct value. A last-key-wins parser would
    # otherwise accept this payload. Also probe field and encoding errors.
    yield "duplicate", b'{"kind":' + json.dumps(row["kind"]).encode() + b',' + line[1:]
    yield "unknown", cert.encode(dict(row, extra=0))
    yield "invalid byte", b"\xff" + line[1:]
    del row["kind"]
    yield "missing", cert.encode(row)


def main():
    expected = cert.recompute()
    original = cert.DATA.read_bytes()
    cert.check_stream(BytesIO(original), expected)
    offset = rejected = 0
    for i, line in enumerate(expected, start=1):
        changes = set()
        for label, changed in attacks(line):
            if changed == line or changed in changes:
                raise RuntimeError(f"redundant attack {i} {label}")
            changes.add(changed)
            damaged = original[:offset] + changed + original[offset + len(line):]
            try:
                cert.check_stream(BytesIO(damaged), expected)
            except cert.InvalidRecord:
                rejected += 1
            else:
                raise RuntimeError(f"accepted corruption {i} {label}")
        if len(changes) != 10:
            raise RuntimeError(f"missing attacks on record {i}")
        offset += len(line)
    print(f"corrupt records rejected={rejected}/{10 * len(expected)} "
          f"({6 * len(expected)} numerical, {4 * len(expected)} structural)")


if __name__ == "__main__":
    main()
