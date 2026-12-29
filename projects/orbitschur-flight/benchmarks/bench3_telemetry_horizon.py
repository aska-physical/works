# SPDX-License-Identifier: Apache-2.0
"""Benchmark 3: exact memory walls and a downlink design table. Integers only. Synthetic."""
from __future__ import annotations

import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from _common import pmap, write  # noqa: E402
from orbitschur_flight import telemetry_horizon as th  # noqa: E402

H = 8
GROUPS = (8, 16, 32, 60, 61, 64, 128, 256)


def symmetry_codes():
    """Protected codes checked over every pair of states and every event."""
    d4, z16, d32 = th.dihedral_table(4), th.cyclic_table(16), th.dihedral_table(32)
    cases = {
        "dihedral_order_8_binary": (d4, th.dihedral4_binary_schedule(), 2),
        "cyclic_order_16_binary": (z16, th.cyclic16_binary_schedule(), 2),
        "dihedral_order_64_ternary": (d32, th.dihedral_marker_schedule(5), 3)}
    out = {}
    for name, (table, schedule, k) in cases.items():
        states = len(table[0])
        out[name] = {
            "states": states, "symbols": k,
            "colliding_window_pairs": th.window_collisions(*th.scheduled_code(table, schedule), H),
            "counting_bound": th.root_ceil(states, H + 1),
            "idle_bound": th.idle_minimum(states, H)}
    return out


def delay_rows():
    out = {}
    for n in (12, 16, 25):
        d = th.PackedDelay(n)
        out[str(n)] = {"image_after_H": th.delay_image(n, H), "protected_bits": d.k,
                       "autonomous_bits": th.bits_for(th.delay_image(n, H)),
                       "digital_bits": d.digital_bits, "packed_bits": d.raw_bits,
                       "contraction_holds": d.contraction_holds()}
    walls = {}
    for k in (1, 2):
        n = th.largest_delay(k, H) + 1
        walls[str(n)] = {"bits_that_fail": k, "capacity": 2 ** (k * (H + 1)),
                         "states_needed": th.delay_image(n, H),
                         "protected_bits": th.protected_bits(n, H),
                         "smallest_alphabet_by_counting": th.root_ceil(th.delay_image(n, H), H + 1)}
    return {"feasible": out, "walls": walls}


def design_table():
    """Smallest protected symbol size allowed for each window length and fault-group order."""
    symbols = {str(g): {str(h): th.idle_minimum(g, h) for h in (1, 2, 4, 6, 8, 10, 12, 16)}
               for g in GROUPS}
    delay = {str(n): {str(h): th.protected_bits(n, h) for h in (1, 2, 4, 8, 16)}
             for n in (1, 2, 4, 8, 12, 16, 17, 25, 26, 34, 35, 64, 128)}
    return {"fault_group_symbols_lower_bound": symbols,
            "fault_group_downlink_bits_lower_bound": {
                g: {h: th.bits_for(k) for h, k in row.items()} for g, row in symbols.items()},
            "delay_line_protected_bits_exact": delay}


def light_time():
    """Representative distances in metres, 60 s controller tick, one-bit reach per window."""
    out = {}
    for name, metres in (("moon", 384_400_000), ("mars_near", 56_000_000_000),
                         ("mars_far", 401_000_000_000), ("jupiter", 778_000_000_000)):
        n = th.light_time_steps(metres, 60)
        out[name] = {"distance_m": metres, "one_way_ticks": n,
                     "protected_bits_to_hold_that_delay": th.protected_bits(n, H),
                     "digital_bits": n + 1}
    return out


def compute() -> dict:
    seq = {name: th.forgetting_sequence(span, q) for name, span, q in (
        ("8bit_half", 254, F(1, 2)), ("q15_half", 65535, F(1, 2)))}
    codes, delays = pmap(_call, [(symmetry_codes,), (delay_rows,)])
    names, table = th.safe_mode_controller()
    return {"benchmark": "telemetry_horizon", "arithmetic": "int and Fraction only",
            "horizons": {k: {"d": v, "H": len(v) - 1} for k, v in seq.items()},
            "idle_capacity": {"N_2(9)": th.necklace_count(2, 9), "N_3(9)": th.necklace_count(3, 9),
                              "certificate": th.idle_capacity_certificate()},
            "symmetry_codes_H8": codes, "delay_H8": delays,
            "safe_mode_example": {"states": list(names), "by_horizon": {
                str(h): {"autonomous_minimum": th.autonomous_minimum(table, h),
                         "largest_image": th.largest_image(table, h),
                         "feedback_counting_minimum": th.capacity_minimum(table, h)}
                for h in range(6)}},
            "design_table": design_table(), "light_time_60s_tick_H8": light_time()}


def _call(f):
    return f()


if __name__ == "__main__":
    write("bench3_telemetry_horizon.json", compute())
