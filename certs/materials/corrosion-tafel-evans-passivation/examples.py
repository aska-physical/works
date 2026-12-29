"""Fixed engineering examples. All record fields carry units or are ratios."""

from fractions import Fraction as Q

import corrosion as law


def evans():
    aa, ac = Q(1, 10000), Q(4, 10000)
    i0a, i0c = Q(1, 1000), Q(1, 4000)
    samples = []
    for potential in (-480, -360, -240):
        x = law.decade(potential, -480, 60)
        y = law.decade(potential, -120, 120)
        ia, ic = law.tafel(i0a, i0c, x, y)
        samples.append({
            "E_mV": potential, "factor_a": str(x), "factor_c": str(y),
            "ia_A_m2": str(ia), "ic_A_m2": str(ic),
            "Ia_A": str(aa * ia), "Ic_A": str(ac * ic),
            "net_A": str(aa * ia - ac * ic),
        })
    mixed = samples[1]
    current = Q(mixed["Ia_A"])
    mass, depth = law.faraday(current, aa, Q(55845, 10**6), 2, 7870)
    x, y = Q(17, 3), Q(5, 13)
    ia, ic = law.tafel(i0a, i0c, x, y)
    return {
        "anode": {"area_m2": str(aa), "i0_A_m2": str(i0a),
                  "equilibrium_mV": -480, "beta_mV_dec": 60},
        "cathode": {"area_m2": str(ac), "i0_A_m2": str(i0c),
                    "equilibrium_mV": -120, "beta_mV_dec": 120},
        "independent_factors": {"factor_a": str(x), "factor_c": str(y),
                                "ia_A_m2": str(ia), "ic_A_m2": str(ic)},
        "samples": samples,
        "mixed": {"E_corr_mV": mixed["E_mV"], "I_corr_A": str(current),
                  "i_corr_A_m2_anode": str(current / aa),
                  "F_C_mol": str(law.FARADAY), "M_kg_mol": "11169/200000",
                  "n": 2, "rho_kg_m3": 7870, "loss_kg_s": str(mass),
                  "penetration_m_s": str(depth)},
    }


def galvanic():
    limit, thickness = Q(1, 10), Q(1, 1000)
    rows = []
    for aa, ac in ((1, 1), (1, 100), (100, 1), (3, 7)):
        area = Q(aa, 10000)
        total, ia = law.limiting(limit, Q(ac, 10000), area)
        loss, rate = law.faraday(total, area, Q(55845, 10**6), 2, 7870)
        rows.append({"Aa_cm2": aa, "Ac_cm2": ac, "I_A": str(total),
                     "ia_A_m2": str(ia), "loss_kg_s": str(loss),
                     "penetration_m_s": str(rate), "time_s": str(thickness / rate),
                     "factor": str(ia / limit)})
    return {"limit_A_m2": str(limit), "thickness_m": str(thickness),
            "M_kg_mol": "11169/200000", "n": 2, "rho_kg_m3": 7870, "cases": rows}


def passivation():
    rows = []
    for e, pit, trans in ((-201, 300, 600), (-200, 300, 600), (-199, 300, 600),
                          (100, 300, 600), (100, 101, 600), (100, 100, 600),
                          (100, 75, 600), (100, 300, 100)):
        rows.append({"E_corr_mV": e, "E_pit_mV": pit, "E_trans_mV": trans,
                     "pitting_margin_mV": pit - e, "state": law.window(-200, e, pit, trans)})
    return {"E_pp_mV": -200, "cases": rows}


def protection():
    current, hours, capacity, utilisation = Q(1, 2), 87600, 2000, Q(4, 5)
    cases = []
    for kg, potential in ((Q(219, 10), -900), (Q(219, 8), -900),
                          (28, -1100), (28, -1101)):
        needed, life = law.protection(current, hours, capacity, utilisation, kg)
        cases.append({"mass_kg": str(kg), "required_kg": str(needed),
                      "life_h": str(life), "surplus_h": str(life - hours),
                      "E_protected_mV": potential, "hydrogen": law.hydrogen(potential, -1100)})
    return {"I_prot_A": str(current), "design_h": hours, "capacity_Ah_kg": capacity,
            "utilisation": str(utilisation), "E_H2_mV": -1100, "cases": cases}
