"""Validate the mathematical claims directly, without importing the generator."""

from fractions import Fraction as F
import json
from pathlib import Path
import runpy


ROOT = Path(__file__).resolve().parent
check_identities = runpy.run_path(str(ROOT / "identities.py"))["check_identities"]
verify_witness = runpy.run_path(str(ROOT / "rounding.py"))["verify_witness"]


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def unique(pairs):
    record = dict(pairs)
    require(len(record) == len(pairs), "duplicate key")
    return record


def reject_number(text):
    raise ValueError(f"expected a rational string, received {text}")


def read(name):
    path = ROOT / "certificates" / f"{name}.json"
    return json.loads(path.read_bytes(), object_pairs_hook=unique, parse_int=reject_number,
                      parse_float=reject_number, parse_constant=reject_number)


def fields(row, names):
    keys = names.split()
    require(type(row) is dict and row.keys() == set(keys), f"expected fields {names}")
    for key in keys:
        text = row[key]
        require(type(text) is str, f"invalid type for {key}")
        value = F(text)
        require(str(value) == text, f"non-canonical rational for {key}")
        yield value


def check_module(record):
    require(type(record) is dict and record.keys() == {"inputs", "limits", "cooling", "generation"},
            "module schema")
    s, r, k, t, h = fields(record["inputs"], "S R K Tc Th")
    d = h-t
    require(min(s, r, k, t, d) > 0, "invalid module parameters")
    z, zt, m, limit, peak, top, low, high, economical, cop_max, p_max, eta_max, carnot = fields(
        record["limits"], "Z ZT m span_max I_peak Q_peak I_low I_high I_COP COP_max P_max eta_max Carnot")
    require(z*r*k == s*s and 2*zt == z*(h+t), "figure of merit")
    require(m > 1 and m*m == 1+zt, "positive square root")
    require(r*peak == s*t and 2*limit == z*t*t, "peak and span")
    require(2*r*(top+k*d) == (s*t)**2 and top == k*(limit-d) >= 0, "cooling limit")
    require(0 < low <= peak <= high and low+high == 2*peak and low*high*r == 2*k*d,
            "zero-cooling roots")
    require((low == high) == (d == limit) == (t*m == h), "double root")
    require(economical*r*(m-1) == s*d and low <= economical <= peak, "COP current")
    require(cop_max*d*(m+1) == m*t-h and 0 <= cop_max < t/d, "COP ceiling")

    require(type(record["cooling"]) is list, "cooling rows")
    currents = []
    for row in record["cooling"]:
        i, qc, qh, work, cop = fields(row, "I Qc Qh power COP")
        require(i > 0 and work > 0, "drive")
        require(2*(qc+k*d) == i*(2*s*t-r*i), "cold heat")
        require(2*(qh+k*d) == i*(2*s*h+r*i), "hot heat")
        require(qh-qc == work == i*(r*i+s*d), "cooling first law")
        require(2*(top-qc) == r*(i-peak)**2, "quadratic gap")
        require(2*qc == r*(i-low)*(high-i), "heating threshold")
        if i > peak:
            require(qc < top, "overdrive")
        if i > high:
            require(qc < 0, "net heating")
        require(cop*work == qc and 2*work*(cop_max-cop) == r*(2*cop_max+1)*(i-economical)**2,
                "COP gap")
        currents.append(i)
    expected = {low/2, low, economical, peak, (peak+high)/2, high, high+peak/4}
    require(currents == sorted(expected), "missing or duplicated cooling point")

    require(4*r*p_max == (s*d)**2, "maximum power")
    require(carnot*h == d and 0 < eta_max < carnot < 1, "Carnot ceiling")
    require(eta_max*(m+t/h) == carnot*(m-1), "maximum efficiency")
    require(type(record["generation"]) is list, "generator rows")
    loads = []
    for row in record["generation"]:
        load, i, power, qh, qc, eta = fields(row, "ratio I power Qh Qc eta")
        require(load > 0 and i*r*(1+load) == s*d, "generator current")
        require(2*(qh-k*d) == i*(2*s*h-r*i) and 2*(qc-k*d) == i*(2*s*t+r*i),
                "generator heat flow")
        require(qh-qc == power == i*i*load*r > 0, "generator first law")
        require((p_max-power)*(1+load)**2 == p_max*(load-1)**2, "load matching gap")
        den = load**2 + (2+z*h)*load + m*m
        require(0 < eta and eta*qh == power and eta*den == z*d*load, "thermal efficiency")
        require((eta_max-eta)*den == eta_max*(load-m)**2, "efficiency gap")
        loads.append(load)
    require(loads == [F(1, 2), 1, m, 2*m], "missing or duplicated generator point")
    return d == limit


def check_couple(row):
    kp, kn, rp, rn, sp, sn, p, n, x, optimum, kr, best, z, zmax = fields(
        row, "kp kn rp rn Sp Sn Ap_Lp An_Ln ratio ratio_opt KR KR_min Z Z_max")
    require(min(kp, kn, rp, rn, p, n, optimum, best) > 0 and sn < 0 < sp, "leg parameters")
    require(x*n == p and optimum**2*rn*kp == rp*kn, "aspect ratio")
    require(kr == (kp*p + kn*n)*(rp/p + rn/n), "series and parallel composition")
    cross = best - kp*rp - kn*rn
    require(cross > 0 and cross**2 == 4*kp*rp*kn*rn, "positive KR root")
    require(x*(kr-best) == kp*rn*(x-optimum)**2, "geometry gap")
    require(z*kr == (sp-sn)**2 == zmax*best, "couple figure of merit")
    require(z == zmax if x == optimum else z < zmax, "strict mismatch loss")
    return x == optimum


def check_metal(row):
    s, sigma, t, lorenz, ke, lattice, zt, ceiling = fields(
        row, "S sigma T L0 ke kL ZT ceiling")
    require(min(s, sigma, t, lorenz) > 0 and lattice >= 0, "metal parameters")
    require(ke == lorenz*sigma*t and s*s < lorenz, "small thermopower hypothesis")
    require(zt*(ke+lattice) == s*s*sigma*t, "metal figure of merit")
    require(ceiling*lorenz == s*s and 0 < zt <= ceiling < 1, "metal ceiling")
    require((ceiling-zt)*ke == zt*lattice and (zt == ceiling) == (lattice == 0),
            "electronic limit")
    return lattice == 0


def check_table(name, check, count, boundary):
    rows = read(name)
    require(type(rows) is list and len(rows) == count, f"{name} count")
    require(len({json.dumps(row, sort_keys=True) for row in rows}) == count, f"{name} duplicates")
    hits = 0
    for index, row in enumerate(rows):
        try:
            hits += check(row)
        except (ValueError, ZeroDivisionError) as error:
            raise ValueError(f"{name} row {index+1}: {error}") from error
    require(hits == boundary, f"{name} boundary coverage")
    return rows


def main():
    theorems, identities = check_identities()
    modules = check_table("modules", check_module, 20, 7)
    check_table("couples", check_couple, 24, 8)
    check_table("metals", check_metal, 12, 4)
    verify_witness(read("binary32"))
    print(f"{theorems} theorems ({identities} polynomial identities), 1 binary32 counterexample")
    cooling = sum(len(row["cooling"]) for row in modules)
    generation = sum(len(row["generation"]) for row in modules)
    print(f"{len(modules)} modules ({cooling} cooling and {generation} generator points), 24 couples, 12 metals")


if __name__ == "__main__":
    main()
