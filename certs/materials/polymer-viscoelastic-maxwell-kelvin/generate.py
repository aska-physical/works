"""Generate the exact tables, or require byte-for-byte reproducibility."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import binary32
from laws import (compliance, kelvin_voigt, maxwell, prony, tangent_peak,
                  work_over_pi, zener)
from specimens import BOUNDS, FREQUENCIES, SIGNED, SOLIDS, SPECTRA


def pair(values):
    return list(map(str, values))


def solid(a, b, tau, eta):
    peak, height = tangent_peak(a, b, tau)
    points = sorted({*FREQUENCIES, peak, Q(1, tau)})
    rows = []
    for w in points:
        s, l = zener(a, b, tau, w)
        rows.append(dict(omega=str(w), maxwell=pair(maxwell(b, tau, w)),
                         kelvin=pair(kelvin_voigt(b, eta, w)),
                         zener=pair((s, l)), tangent=str(l / s)))
    exceed = []
    for bound in BOUNDS:
        w = Q(bound + b, eta)
        loss = kelvin_voigt(b, eta, w)[1]
        exceed.append(dict(bound=str(bound), omega=str(w), loss=str(loss)))
    return dict(equilibrium=str(a), spring=str(b), tau=str(tau), viscosity=str(eta),
                tangent_peak=pair((peak, height)), above_bound=exceed, rows=rows)


def spectrum(a, branches, amplitude):
    rows = []
    for w in FREQUENCIES:
        s, l = prony(a, branches, w)
        row = dict(omega=str(w), modulus=pair((s, l)),
                   work_over_pi=str(work_over_pi(l, amplitude)))
        if s:
            u, v = compliance(s, l)
            row.update(compliance=pair((u, v)), tangent=str(l / s), product=str(s * u))
        rows.append(row)
    return dict(equilibrium=str(a), branches=list(map(pair, branches)),
                amplitude=str(amplitude), rows=rows)


def signed(a, branches, omega, amplitude):
    s, l = prony(a, branches, omega, allow_signed=True)
    return dict(equilibrium=str(a), branches=list(map(pair, branches)), omega=str(omega),
                amplitude=str(amplitude), modulus=pair((s, l)),
                work_over_pi=str(work_over_pi(l, amplitude)))


def tables():
    return {
        "solids.json": [solid(*args) for args in SOLIDS],
        "spectra.json": [spectrum(*args) for args in SPECTRA],
        "signed.json": signed(*SIGNED),
        "binary32.json": binary32.generate(),
    }


def regenerate(write=False):
    blobs = {}
    manifest = []
    for name, table in sorted(tables().items()):
        data = (json.dumps(table, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()
        path = Path("certificates") / name
        blobs[path] = data
        manifest.append(f"{sha256(data).hexdigest()}  {path.as_posix()}\n")
    blobs[Path("SHA256SUMS")] = "".join(manifest).encode()
    if write:
        (ROOT / "certificates").mkdir(exist_ok=True)
    for path, data in blobs.items():
        target = ROOT / path
        if write:
            target.write_bytes(data)
        elif target.read_bytes() != data:
            raise ValueError(f"regeneration mismatch in {path}")
    print(f"{len(manifest)} exact tables and SHA256SUMS " +
          ("written" if write else "match byte for byte"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace the committed tables")
    regenerate(parser.parse_args().write)
