"""Write canonical certificates on request. By default compare every byte."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, isqrt
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parent
TABLES = runpy.run_path(str(ROOT / "domain.py"))["TABLES"]


def polarisation(j0, u):
    j = j0 * (u - 1 / u)
    s = abs(u - 1) / (u + 1)
    lower = 4 * s
    upper = lower + 4 * s**3 / (3 * (1 - s**2))
    return dict(j0=j0, u=u, j=j, reverse=j0 * (1 / u - u),
                abs_x_lower=lower, abs_x_upper=upper, power_lower=abs(j) * lower,
                linear_relative_bound=s**2 / (1 - s**2),
                tafel_fraction=min(u, 1 / u)**2)


def rectification(a, b, z):
    forward = z**a - 1 / z**(b - a)
    reverse = 1 / z**a - z**(b - a)
    # Match the forward current with the magnitude at a reversed drive.
    lo, hi = Q(1), z**b + 1
    for _ in range(48):
        mid = (lo + hi) / 2
        if mid**(b - a) - 1 / mid**a < forward:
            lo = mid
        else:
            hi = mid
    return dict(alpha=Q(a, b), z=z, forward=forward, reverse=reverse,
                rectified=forward + reverse, ratio=-forward / reverse,
                match_lower=lo, match_upper=hi, tafel_fraction=1 / z**b)


def plating(soc, temp, bias, slope):
    u = 180 - 120 * soc
    ra, rct = Q(596, temp), Q(298 * slope, temp)
    wall = (u - bias) / (ra + rct)
    last = max(-1, ceil(1000 * wall) - 1)
    return dict(soc=soc, temperature=temp, equilibrium=u, anode_resistance=ra,
                loss=bias, transfer_resistance=rct, wall=wall, last_mA=last,
                margin_before=u - bias - (ra + rct) * last / 1000 if last >= 0 else None,
                margin_after=u - bias - (ra + rct) * (last + 1) / 1000)


def log_estimate(u):
    # Use 16 terms after range reduction to find candidate endpoints.
    # The checker proves their signs without relying on this estimate.
    s = (u - 1) / (u + 1)
    return 2 * sum(s**n / n for n in range(1, 32, 2))


def coupled(soc, temp):
    equilibrium = 180 - 120 * soc
    ra = Q(596, temp)
    vt = Q(257 * temp, 2980)
    log_two = log_estimate(Q(2))
    lo, hi = Q(1), Q(9)
    for _ in range(35):
        mid = (lo + hi) / 2
        reduced, shifts = mid, 0
        while reduced > 2:
            reduced /= 2
            shifts += 1
        loss = 2 * vt * (shifts * log_two + log_estimate(reduced))
        if equilibrium - 10 * ra * (mid - 1 / mid) > loss:
            lo = mid
        else:
            hi = mid
    return dict(soc=soc, temperature=temp, thermal_voltage=vt, equilibrium=equilibrium,
                anode_resistance=ra, exchange_amps=10, u_lower=lo, u_upper=hi,
                last_mA=10000 * (lo - 1 / lo) // 1)


def growth(initial, k, m):
    if initial:
        root = 2 * initial * m / (2 * k - m**2)
        length = initial + m * root
    else:
        root = m
        twice = 2 * k
        length = root * Q(isqrt(twice.numerator), isqrt(twice.denominator))
    return dict(initial=initial, k=k, parameter=m, root=root, time=root**2,
                length=length, retention=1 - (length - initial) / 100)


def balance(n, p, fraction):
    transfer = p * fraction
    return dict(negative=n, positive=p, fraction=fraction, ratio=Q(n, p),
                margin=n - transfer, surplus=max(Q(0), transfer - n))


def ohmic(v, r, load, coulombic, conductance, delta):
    i = load * v / r
    out, incoming = v - i * r, v + i * r
    peak = v / (2 * r)
    return dict(ocv=v, resistance=r, load=load, current=i, coulombic=coulombic,
                energy=coulombic * out / incoming, discharge=out / v, power=i * out,
                peak_current=peak, peak_power=v**2 / (4 * r),
                conductance=conductance, headroom=delta,
                heat_margin=conductance * delta - i**2 * r,
                steady_rise=i**2 * r / conductance)


def counterexamples():
    # Small witnesses to over-strong versions of the claims.
    return {
        "odd_for_every_alpha": dict(alpha="2/3", z=2, forward="7/2",
                                    reverse="-7/4", match_lower=3, match_upper=4),
        "finite_drive_always_dissipates": dict(j0=0, u=3, current=0),
        "wall_is_admissible": dict(equilibrium=120, loss=30, resistance=3,
                                   at_wall=30, above_wall=31, above_margin=-3),
        "full_transfer_always_fits": dict(negative=2900, positive=3000, surplus=100),
        "square_time_implies_rational_thickness": dict(initial=1, k=1, time=1, square=3),
        "half_round_trip_at_peak": dict(ocv=4, resistance="1/10", amps=20,
                                       discharge="1/2", energy="1/3"),
        "positive_output_implies_thermal_margin": dict(ocv=4, resistance="1/10", amps=10,
                                                      cooling=9, heat=10),
        "binary32_preserves_charge": runpy.run_path(str(ROOT / "drift.py"))["generate"](),
    }


def encode(row):
    return (json.dumps(row, default=str, sort_keys=True, separators=(",", ":")) + "\n").encode("ascii")


def files():
    for name, grid in TABLES.items():
        calculate = globals()[name]
        yield f"data/{name}.jsonl", b"".join(encode(calculate(*case)) for case in grid())
    examples = json.dumps(counterexamples(), indent=2, sort_keys=True)
    yield "data/counterexamples.json", (examples + "\n").encode("ascii")
    yield "data/points.tsv", runpy.run_path(str(ROOT / "points.py"))["render"]()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace tables and SHA256SUMS")
    options = parser.parse_args()
    outputs = dict(files())
    outputs["SHA256SUMS"] = "".join(
        f"{sha256(content).hexdigest()}  {name}\n"
        for name, content in sorted(outputs.items())
    ).encode("ascii")
    if options.write:
        (ROOT / "data").mkdir(exist_ok=True)
    for name, content in outputs.items():
        path = ROOT / name
        if options.write:
            path.write_bytes(content)
        elif path.read_bytes() != content:
            raise ValueError(f"regeneration mismatch in {name}")
    if {p.name for p in (ROOT / "data").iterdir()} != {
            Path(name).name for name in outputs if name.startswith("data/")}:
        raise ValueError("unexpected data directory contents")
    print("Wrote" if options.write else "Byte-verified", len(outputs) - 1, "files and SHA256SUMS")


if __name__ == "__main__":
    main()
