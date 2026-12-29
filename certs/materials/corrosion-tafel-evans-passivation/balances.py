"""Check recorded inputs, conservation laws and inequalities without the generator."""

from fractions import Fraction as Q
import re


F = Q("96485.3321233100184")
M = Q("0.055845")
RHO = 7870


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def shape(row, fields):
    require(type(row) is dict and row.keys() == set(fields.split()), "unexpected fields")


def read(row, fields):
    """Rational values have one canonical string form, including whole numbers."""
    values = []
    for key in fields.split():
        text = row[key]
        require(type(text) is str and
                re.fullmatch(r"-?(0|[1-9][0-9]{0,99})(/[1-9][0-9]{0,99})?", text),
                "invalid rational " + key)
        number = Q(text)
        require(str(number) == text, "unreduced " + key)
        values.append(number)
    return values


def metal(row):
    require(read(row, "M_kg_mol") == [M] and row["n"] == 2 and
            row["rho_kg_m3"] == RHO, "unexpected metal properties")


def faraday(row, current, area):
    loss, depth = read(row, "loss_kg_s penetration_m_s")
    require(loss * 2 * F == M * current, "charge per unit mass")
    require(RHO * area * depth == loss, "volume balance")


def evans(record):
    shape(record, "anode cathode independent_factors samples mixed")
    require(record["anode"] == {"area_m2": "1/10000", "i0_A_m2": "1/1000",
                                "equilibrium_mV": -480, "beta_mV_dec": 60},
            "unexpected anodic parameters")
    require(record["cathode"] == {"area_m2": "1/2500", "i0_A_m2": "1/4000",
                                  "equilibrium_mV": -120, "beta_mV_dec": 120},
            "unexpected cathodic parameters")
    aa, ac = Q(1, 10000), Q(4, 10000)
    fields = "factor_a factor_c ia_A_m2 ic_A_m2"
    shape(record["independent_factors"], fields)
    x, y, ia, ic = read(record["independent_factors"], fields)
    require((x, y) == (Q(17, 3), Q(5, 13)), "off-grid factors")
    require(1000 * ia == x and 4000 * ic * y == 1, "off-grid Tafel laws")
    rows = record["samples"]
    require([r["E_mV"] for r in rows] == [-480, -360, -240], "potential grid")
    # A 120 mV step advances the two exponents by two and one respectively.
    for k, row in enumerate(rows):
        shape(row, fields + " E_mV Ia_A Ic_A net_A")
        x, y, ia, ic = read(row, fields)
        require(x == 100**k and 1000 * y == 10**k, "decade factors")
        require(ia * 1000 == x and ic * y * 4000 == 1, "Tafel densities")
        a, c, net = read(row, "Ia_A Ic_A net_A")
        require(a == aa * ia and c == ac * ic and a == c + net, "branch currents")
        require((net > 0) - (net < 0) == k - 1, "Evans crossing")
    mixed = record["mixed"]
    shape(mixed, "E_corr_mV I_corr_A i_corr_A_m2_anode F_C_mol M_kg_mol n rho_kg_m3 "
                 "loss_kg_s penetration_m_s")
    metal(mixed)
    total, density, constant = read(mixed, "I_corr_A i_corr_A_m2_anode F_C_mol")
    require(constant == F and mixed["E_corr_mV"] == rows[1]["E_mV"], "mixed inputs")
    ia, ic = read(rows[1], "ia_A_m2 ic_A_m2")
    require(total == aa * ia == ac * ic == Q(1, 100000), "charge balance")
    require(density == ia == 4 * ic > ic, "unequal densities at equilibrium")
    faraday(mixed, total, aa)


def galvanic(record):
    shape(record, "limit_A_m2 thickness_m M_kg_mol n rho_kg_m3 cases")
    metal(record)
    limit, depth = read(record, "limit_A_m2 thickness_m")
    require((limit, depth) == (Q(1, 10), Q(1, 1000)), "plateau or thickness")
    rows = record["cases"]
    areas = [(r["Aa_cm2"], r["Ac_cm2"]) for r in rows]
    require(areas == [(1, 1), (1, 100), (100, 1), (3, 7)], "area set")
    base, duration = read(rows[0], "penetration_m_s time_s")
    for row, (aa, ac) in zip(rows, areas):
        shape(row, "Aa_cm2 Ac_cm2 I_A ia_A_m2 loss_kg_s penetration_m_s time_s factor")
        total, ia, factor = read(row, "I_A ia_A_m2 factor")
        require(ia * aa == ac * limit == 10000 * total, "diffusion current balance")
        require(aa * factor == ac and ia == limit * factor, "area multiplier")
        faraday(row, total, Q(aa, 10000))
        rate, time = read(row, "penetration_m_s time_s")
        require(rate * time == depth and rate == factor * base and
                time * factor == duration, "time to fixed penetration")
    small, = read(rows[1], "ia_A_m2")
    large, = read(rows[2], "ia_A_m2")
    require(small == limit * 100 > limit > large == limit / 100, "local density cap")


def passivation(record):
    shape(record, "E_pp_mV cases")
    pp, rows = record["E_pp_mV"], record["cases"]
    require(pp == -200 and len(rows) == 8, "passivation inputs")
    for k, row in enumerate(rows):
        shape(row, "E_corr_mV E_pit_mV E_trans_mV pitting_margin_mV state")
        e, pit, trans = (row[key] for key in ("E_corr_mV", "E_pit_mV", "E_trans_mV"))
        require(e == (-201, -200, -199, 100, 100, 100, 100, 100)[k] and
                pit == (300, 300, 300, 300, 101, 100, 75, 300)[k] and
                trans == (100 if k == 7 else 600), "threshold sweep")
        require(row["pitting_margin_mV"] + e == pit, "pitting margin")
        gates = {
            "at or below passivation": e <= pp,
            "passive": pp < e < min(pit, trans),
            "pitting": pit <= e and pit <= trans,
            "transpassive": trans <= e and trans < pit,
        }
        require(sum(gates.values()) == 1 and gates.get(row["state"]), "wrong window")
    require([row["state"] for row in rows[3:]] ==
            ["passive", "passive", "pitting", "pitting", "transpassive"],
            "upper threshold counterexamples")


def protection(record):
    shape(record, "I_prot_A design_h capacity_Ah_kg utilisation E_H2_mV cases")
    require(record["I_prot_A"] == "1/2" and record["design_h"] == 87600 and
            record["capacity_Ah_kg"] == 2000 and record["utilisation"] == "4/5"
            and record["E_H2_mV"] == -1100, "protection inputs")
    rows = record["cases"]
    require(len(rows) == 4, "missing protection case")
    for k, row in enumerate(rows):
        shape(row, "mass_kg required_kg life_h surplus_h E_protected_mV hydrogen")
        kg, needed, life, surplus = read(row, "mass_kg required_kg life_h surplus_h")
        require(kg == (Q(219, 10), Q(219, 8), 28, 28)[k], "installed mass")
        require(1600 * needed == 43800 and 1600 * kg == life / 2, "charge budget")
        require(life == 87600 + surplus and (surplus >= 0) == (kg >= needed),
                "lifetime criterion")
        e = row["E_protected_mV"]
        margin = e - record["E_H2_mV"]
        require(e == (-900, -900, -1100, -1101)[k], "protected potential")
        conditions = {"above threshold": margin > 0, "at threshold": margin == 0,
                      "overprotection": margin < 0}
        require(conditions.get(row["hydrogen"]), "hydrogen gate")
    require(Q(rows[0]["mass_kg"]) * 2000 == 43800 and Q(rows[0]["surplus_h"]) < 0,
            "ignoring utilisation should fail")
    require(Q(rows[-1]["surplus_h"]) > 0 and rows[-1]["hydrogen"] == "overprotection",
            "sufficient capacity cannot exclude excess polarisation")
