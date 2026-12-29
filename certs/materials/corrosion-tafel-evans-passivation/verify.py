"""Validate the mathematical evidence independently of regeneration and hashes."""

import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import balances
import binary32
import stern


# A repeated experiment never increases the number of distinct laws.
# Each entry contains the checker, theorems, then counterexamples.
SUITE = {
    "evans": (balances.evans,
              ("Tafel factors", "unique Evans balance", "Faraday penetration"),
              ("balanced currents with unequal densities",)),
    "stern": (stern.verify,
              ("zero-bias derivative", "inverse product", "slope symmetry"), ()),
    "galvanic": (balances.galvanic,
                 ("plateau area ratio", "time to fixed penetration"),
                 ("local dissolution above the cathodic limit",)),
    "passivation": (balances.passivation,
                    ("open passive window",),
                    ("chloride removes the pitting margin", "earlier transpassive onset")),
    "protection": (balances.protection,
                   ("minimum installed mass", "constant-load service time"),
                   ("nominal capacity shortfall", "overprotection despite spare capacity")),
    "binary32": (binary32.verify, (), ("zero rounded current at positive overpotential",)),
}


def _reject(token):
    raise ValueError(f"invalid numerical token {token}")


def _unique(pairs):
    row = dict(pairs)
    if len(pairs) != len(row):
        raise ValueError("duplicate key")
    return row


def decode(data):
    record = json.loads(data.decode("utf-8"), parse_float=_reject,
                        parse_constant=_reject, object_pairs_hook=_unique)
    canonical = (json.dumps(record, sort_keys=True, indent=2) + "\n").encode("ascii")
    if canonical != data:
        raise ValueError("non-canonical serialisation")
    return record


def validate(name, record):
    def types(node):
        if type(node) is dict:
            for child in node.values():
                types(child)
        elif type(node) is list:
            for child in node:
                types(child)
        elif type(node) not in (str, int):
            raise ValueError("unexpected leaf type")

    types(record)
    try:
        SUITE[name][0](record)
    except (KeyError, TypeError, IndexError, ZeroDivisionError) as exc:
        raise ValueError("malformed " + name + " certificate") from exc


def read_all():
    directory = ROOT / "certificates"
    if set(directory.iterdir()) != {directory / f"{key}.json" for key in SUITE}:
        raise ValueError("incomplete or unexpected certificate inventory")
    records = {}
    for name in SUITE:
        records[name] = decode((directory / f"{name}.json").read_bytes())
        validate(name, records[name])
    # On the anode reference area the example must also have a Stern–Geary case.
    evans = records["evans"]
    if not any(case["i_corr_A_per_m2"] == evans["mixed"]["i_corr_A_m2_anode"] and
               case["beta_a_V_per_decade"] == "3/50" and case["beta_c_V_per_decade"] == "3/25"
               for case in records["stern"]["cases"]):
        raise ValueError("missing Evans tangent")
    return records


def main():
    read_all()
    laws = [law for _, theorems, _ in SUITE.values() for law in theorems]
    failures = [case for _, _, cases in SUITE.values() for case in cases]
    if len(set(laws + failures)) != len(laws + failures):
        raise ValueError("duplicate claim")
    print(f"Verified {len(laws)} theorems and {len(failures)} counterexamples")


if __name__ == "__main__":
    main()
