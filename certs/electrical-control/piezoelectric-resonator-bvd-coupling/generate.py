"""Generate deterministic rational certificates in a specified directory."""

import hashlib
import json
from fractions import Fraction as F
from pathlib import Path
import sys

# Isolated execution omits the script directory. Add only this source tree.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from bvd import Resonator, material
from examples import DESIGNS, MATERIALS
import laws
import quartz


def sample(part, s):
    point = part.at_squared(s)
    return {"Y": point.admittance, "Z": point.impedance, "inductive": point.inductive}


def sweep(name, L, c, p, r, load):
    ideal = Resonator(L, c, p)
    device = Resonator(L, c, p, r)
    shunted = Resonator(L, c, p + load, r)
    S, P = ideal.series_squared, ideal.parallel_squared
    loads = [(F(load) / 10, ideal.load_squared(F(load) / 10)),
             (F(load), ideal.load_squared(load)),
             (10 * F(load), ideal.load_squared(10 * load))]
    witness = device.inductive_witness()
    grid = {S / 2, S, (S + P) / 2, P, 2 * P, *(w for _, w in loads)}
    if witness is not None:
        grid.add(witness)
    if name == "quartz":
        grid.add(F(60_000_004**2))
    if name == "tangent":
        grid.add(2 * S)
    return {
        "name": name,
        "Lm_Cm_C0_Rm_CL": list(map(F, (L, c, p, r, load))),
        "series2": S, "parallel2": P, "k_eff2": ideal.coupling_squared,
        "M2": device.merit_squared, "inductive_witness2": witness,
        "CL_and_omegaL2": loads,
        "sweep": [{"omega2": s, "lossless": sample(ideal, s),
                   "lossy": sample(device, s), "extra_shunt": sample(shunted, s)}
                  for s in sorted(grid)],
    }


def counterexamples():
    part = Resonator(1, 1, 1)
    s = part.load_squared(1)
    device = Resonator(1, 1, 1, F(1, 3))
    damped = Resonator(1, 1, 1, F(4, 9))
    return {
        "shunt-only prefactor": {
            "omega2": s, "omega_Im_Z": part.at_squared(s).impedance[1],
            "misnormalised": -(1 - s) / (1 - s / 2),
        },
        "motional Q convention": {
            "Rm": device.Rm, "omega2": s, "M2": device.merit_squared,
            "omega_Im_Z": device.at_squared(s).impedance[1],
            "Qm2_times_k_eff4": device.series_squared * (device.Lm / device.Rm)**2
                                * device.coupling_squared**2,
        },
        "converse above two": {
            "Rm": damped.Rm, "M2": damped.merit_squared,
            "inductive_witness2": damped.inductive_witness(),
            "discriminant": (1 - damped.Rm**2)**2 - 4 * damped.Rm**2,
        },
        "quartz": quartz.witness(),
    }


def certificates():
    return {
        "laws.json": laws.expand(statements=False),
        "designs.json": [sweep(*design) for design in DESIGNS],
        "energy.json": [{"s_E_epsilon_T_d": list(map(F, terms)),
                         "k2_and_stable": material(*terms)} for terms in MATERIALS],
        "counterexamples.json": counterexamples(),
    }


def encode(value):
    if type(value) is F:
        return str(value)
    raise TypeError("unexpected certificate type")


def generate(directory):
    directory.mkdir(exist_ok=True, parents=True)
    manifest = []
    for name, document in sorted(certificates().items()):
        content = json.dumps(document, default=encode, indent=2, sort_keys=True, allow_nan=False)
        payload = (content + "\n").encode("ascii")
        (directory / name).write_bytes(payload)
        manifest.append(f"{hashlib.sha256(payload).hexdigest()}  {name}\n")
    (directory / "SHA256SUMS").write_bytes("".join(manifest).encode("ascii"))


if __name__ == "__main__":
    if len(sys.argv) == 1:
        from tempfile import TemporaryDirectory
        with TemporaryDirectory() as folder:
            generate(Path(folder))
            print((Path(folder) / "SHA256SUMS").read_text(encoding="ascii"), end="")
    elif len(sys.argv) == 2:
        generate(Path(sys.argv[1]))
    else:
        raise SystemExit("expected an optional output directory")
