"""Produce canonical certificate bytes, without invoking the checker."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from laws import PI_HI, PI_LO, PI_STAR, Weld, Track, interval_test, pi_bounds
import rounding


def theorem(name, **values):
    return dict(name=name, kind="theorem", **values)


def welding():
    lower, upper = pi_bounds()
    pi = theorem("Rational enclosure of pi", machin=[lower, upper],
                 enclosure=[PI_LO, PI_HI], surrogate=PI_STAR,
                 native_enclosure=[F(103993, 33102), F(104348, 33215)])

    weld = Weld(3000, F(4, 5), F(4, 1000), 35, 50)
    centre = theorem("Trailing centreline and inverse isotherm",
                     power_W=weld.power, efficiency=weld.efficiency,
                     speed_m_s=weld.speed, k_W_m_K=weld.conductivity,
                     net_W=weld.net, heat_J_m=weld.heat, preheat_C=weld.preheat,
                     samples=[], isotherms=[])
    for r in (F(1, 200), F(1, 100), F(1, 50)):
        xi = -r
        centre["samples"].append(dict(r_m=r, xi_m=xi, sum_m=r + xi,
                                      pi_rise_K=weld.rise_times_pi(r)))
    cooling = theorem("Centreline cooling at a crossing", crossings=[])
    for tc in (500, 650, 800):
        centre["isotherms"].append(dict(critical_C=tc, pi_distance_m=weld.distance_times_pi(tc)))
        cooling["crossings"].append(dict(critical_C=tc, pi_time_s=weld.crossing_times_pi(tc),
                                          rate_over_pi=weld.rate_over_pi(tc)))

    times = theorem("Time from 800 to 500 degrees", window_s=[3, 8], trials=[])
    preheat = theorem("Quadratic preheat reduction", critical_C=800, trials=[])
    for base in (50, 200, 350):
        trial = replace(weld, preheat=base)
        elapsed = trial.t85_times_pi()
        bounds = [elapsed / PI_HI, elapsed / PI_LO]
        inside = 3 <= bounds[0] and bounds[1] <= 8
        times["trials"].append(dict(preheat_C=base, pi_t85_s=elapsed,
                                    enclosure_s=bounds, inside=inside))
        rate = trial.rate_over_pi(800)
        preheat["trials"].append(dict(preheat_C=base, rise_K=trial.delta(800),
                                      rate_over_pi=rate, ratio=rate / weld.rate_over_pi(800)))

    obstruction = theorem("Heat input and the cooling limit", critical_C=800,
                          limit_K_s=150, trials=[])
    for base, speed in ((50, 4), (200, 4), (200, 6)):
        trial = replace(weld, preheat=base, speed=F(speed, 1000))
        rate = trial.rate_over_pi(800)
        obstruction["trials"].append(dict(
            preheat_C=base, speed_m_s=trial.speed, heat_J_m=trial.heat,
            critical_heat_over_pi=trial.critical_heat_over_pi(800, 150),
            rate_over_pi=rate, comparison=interval_test(rate, 150)))

    plate = replace(weld, preheat=200)
    tc, capacity = 575, 4_000_000
    crossover = theorem("Thickness and the two limiting rates", preheat_C=200,
                        critical_C=tc, capacity_J_m3_K=capacity,
                        critical_thickness_squared_m2=plate.thickness_squared(tc, capacity),
                        thick_rate_over_pi=plate.rate_over_pi(tc), trials=[])
    for h in (F(2, 1000), F(20, 1000), F(40, 1000)):
        tau2 = plate.tau_squared(tc, capacity, h)
        sheet = plate.sheet_rate_over_pi(tc, capacity, h)
        crossover["trials"].append(dict(thickness_m=h, tau_squared=tau2,
                                         sheet_rate_over_pi=sheet,
                                         thick_to_sheet=plate.rate_over_pi(tc) / sheet))
    return [pi, centre, cooling, times, preheat, obstruction, crossover]


def powder():
    base = Track(200, 400, F(1, 10), F(1, 20), 9)
    partition = theorem("Energy, overlap and enthalpy partition", hatch_mm=base.hatch,
                        layer_mm=base.layer, coefficient=base.coefficient,
                        floor_J_mm3=100, key_limit=30, trials=[])
    for power, speed in ((200, 400), (100, 300), (400, 800), (400, 1000)):
        track = replace(base, power=power, speed=speed)
        for width in (100, 99):
            for depth in (50, 49):
                flags = track.obstructions(F(width, 1000), F(depth, 1000), 100, 30)
                partition["trials"].append(dict(
                    power_W=power, speed_mm_s=speed, width_um=width, depth_um=depth,
                    energy_J_mm3=track.energy, enthalpy_squared=track.enthalpy_squared,
                    obstructions=flags))

    scaling = theorem("Simultaneous scaling of power and speed", trials=[])
    for s in (F(1, 2), F(1), F(3, 2), F(2)):
        track = replace(base, power=base.power*s, speed=base.speed*s)
        scaling["trials"].append(dict(
            factor=s, energy_ratio=track.energy / base.energy,
            enthalpy_squared_ratio=track.enthalpy_squared / base.enthalpy_squared,
            aspect_ratio_factor=track.aspect(30) / base.aspect(30),
            front_rate_ratio=track.front_rate(1000) / base.front_rate(1000)))

    width = F(120, 1000)
    example = dict(name="Equal energy density across the keyhole limit",
                   kind="counterexample", hatch_mm=base.hatch, layer_mm=base.layer,
                   coefficient=base.coefficient, width_mm=width, phi=30,
                   gradient_K_mm=1000, floor_J_mm3=100, key_limit=36, tracks=[])
    for track in (base, replace(base, power=400, speed=800)):
        aspect = track.aspect(30)
        depth = width * aspect
        example["tracks"].append(dict(
            power_W=track.power, speed_mm_s=track.speed,
            line_energy_J_mm=F(track.power, track.speed), energy_J_mm3=track.energy,
            enthalpy_squared=track.enthalpy_squared, depth_mm=depth,
            depth_to_width=aspect, front_rate_K_s=track.front_rate(1000),
            obstructions=track.obstructions(width, depth, 100, 36)))
    return [partition, scaling, example]


def documents():
    return {"welding.json": welding(), "powder.json": powder(), "rounding.json": rounding.build()}


def encode(value):
    if type(value) is F:
        return str(value)
    raise TypeError("unsupported certificate field")


def render():
    return {name: (json.dumps(records, indent=2, sort_keys=True, default=encode) + "\n").encode()
            for name, records in documents().items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace certificate files")
    args = parser.parse_args()
    directory = ROOT / "certificates"
    if args.write:
        directory.mkdir(exist_ok=True)
    files = render()
    for name, data in files.items():
        path = directory / name
        if args.write:
            path.write_bytes(data)
        if path.read_bytes() != data:
            raise SystemExit(f"certificate differs: {name}")
    if set(p.name for p in directory.iterdir()) != files.keys():
        raise SystemExit("unexpected certificate files")
    print(f"Regeneration matched {len(files)} certificate files byte for byte")


if __name__ == "__main__":
    main()
