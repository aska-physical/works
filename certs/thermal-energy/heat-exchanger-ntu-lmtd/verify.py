"""Check the physics and algebra without calling the certificate generator."""

from fractions import Fraction as F
import json
from pathlib import Path
import runpy


ROOT = Path(__file__).resolve().parent
DOMINANCE = runpy.run_path(str(ROOT / "dominance.py"))
ROUNDING = runpy.run_path(str(ROOT / "rounding.py"))
LAWS = runpy.run_path(str(ROOT / "laws.py"))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def log_interval(x):
    """Independent evaluation using a dyadic exponent and explicit odd powers."""
    require(type(x) is F and x > 0, "logarithm domain")
    y = x if x >= 1 else 1/x
    k = y.numerator.bit_length() - y.denominator.bit_length()
    if y < (1 << k):
        k -= 1
    u = y/(1 << k)
    require(1 <= u < 2, "range reduction")
    lo, error = F(0), F(0)
    for z, count in ((F(1, 3), k), ((u-1)/(u+1), 1)):
        require(0 <= z <= F(1, 3), "series domain")
        lo += 2*count*sum(z**j/j for j in range(1, 20, 2))
        error += 2*count*z**21/(21*(1-z**2))
    return (lo, lo+error) if x >= 1 else (-lo-error, -lo)


def rational(value):
    require(type(value) is str, "rational string required")
    try:
        result = F(value)
    except ZeroDivisionError as exc:
        raise ValueError("zero denominator") from exc
    require(str(result) == value, "non-canonical rational")
    return result


def numbers(row, fields):
    require(type(row) is dict and set(row) == set(fields.split()), "wrong fields")
    return {k: rational(v) for k, v in row.items()}


def check_mean(row):
    t = numbers(row, "d1 d2 UA ln_lo ln_hi L_lo L_hi Q_lo Q_hi arithmetic_duty")
    a, b, g = t["d1"], t["d2"], t["UA"]
    require(min(a, b, g) > 0, "mean domain")
    lo, hi = log_interval(a/b)
    require((lo, hi) == (t["ln_lo"], t["ln_hi"]), "log enclosure")
    l, u = t["L_lo"], t["L_hi"]
    require(t["Q_lo"] == g*l and t["Q_hi"] == g*u
            and 2*t["arithmetic_duty"] == g*(a+b), "mean duties")
    if a == b:
        require(lo == hi == 0 and l == u == a, "equal-gap limit")
    else:
        require(l*max(abs(lo), abs(hi)) == u*min(abs(lo), abs(hi)) == abs(a-b),
                "inverted logarithm")
        require(0 < l < u and a*b < l*l and t["Q_hi"] < t["arithmetic_duty"],
                "strict logarithmic sandwich")
    return a, b, g


def stream(row, design):
    fields = "Ch Cc Q h_in c_in h_out c_out d1 d2 outlet_gap S_lo S_hi"
    require(type(row) is dict and row.get("layout") in ("counter", "parallel"), "layout")
    counter = row["layout"] == "counter"
    if design:
        fields += " Cr epsilon N_lo N_hi"
        if not counter or row.get("Ch") != row.get("Cc"):
            fields += " factor"
    elif rational(row.get("d1")) < 0 and rational(row.get("d2")) < 0:
        fields += " signed_L_lo signed_L_hi"
    t = numbers({k: v for k, v in row.items() if k != "layout"}, fields)
    h, c, ho, co = (t[k] for k in ("h_in", "c_in", "h_out", "c_out"))
    ch, cc, q = t["Ch"], t["Cc"], t["Q"]
    require((h, c) == (400, 300) and min(ch, cc, ho, co, q) > 0, "stream domain")
    require(ch*(h-ho) == q == cc*(co-c), "energy balance")
    a, b = t["d1"], t["d2"]
    require((a, b) == ((h-co, ho-c) if counter else (h-c, ho-co))
            and t["outlet_gap"] == ho-co, "terminal pairing")

    # Use the hot-side entropy decrease as a positive magnitude.
    hlow, hhigh = log_interval(h/ho)
    clow, chigh = log_interval(co/c)
    require(t["S_lo"] == cc*clow-ch*hhigh < t["S_hi"] == cc*chigh-ch*hlow,
            "entropy enclosure")
    return t


def check_design(row):
    t = stream(row, True)
    ch, cc, q = t["Ch"], t["Cc"], t["Q"]
    a, b = sorted((t["d1"], t["d2"]))
    e, r, span = t["epsilon"], t["Cr"], t["h_in"] - t["c_in"]
    c = min(ch, cc)
    require(0 < r <= 1 and r*max(ch, cc) == c and 0 < e < 1 and
            q == e*c*span, "capacity ratio or effectiveness")
    require(a > 0 and t["S_lo"] > 0, "local or global second law")
    require(t["outlet_gap"] == span*(1-(1+r)*e), "outlet cross threshold")
    counter = row["layout"] == "counter"
    if counter and r == 1:
        n = t["N_lo"]
        require(n > 0 and n == t["N_hi"] and e == n*(1-e)
                and a == b and q == c*n*a, "balanced counter-flow")
        return "balanced", n

    f = t["factor"]
    require(0 < f < 1 and f*b == a, "exponential gap ratio")
    if counter:
        require(1-e == f*(1-r*e) and ((t["outlet_gap"] < 0) == (f < r)),
                "counter-flow law")
        scale = 1-r
    else:
        require(1-(1+r)*e == f and t["outlet_gap"] == f*span > 0
                and e < 1/(1+r), "parallel ceiling and no cross")
        scale = 1+r
    # NTU = ln(b/a)/scale and L = (b-a)/ln(b/a), so the logarithm
    # cancels exactly from UA*L.
    require(c*(b-a) == scale*q, "LMTD duty")
    require(0 < t["N_lo"] < t["N_hi"] and
            (scale*t["N_lo"], scale*t["N_hi"]) == log_interval(b/a), "NTU enclosure")
    return row["layout"], ch, cc, f


def check_violation(row):
    t = stream(row, False)
    a, b = t["d1"], t["d2"]
    require(a != 0 and b < 0 and t["Q"]*b < 0, "negative local driving force")
    if a > 0:
        require(t["S_lo"] > 0 and a*b < 0, "hidden pinch")
    else:
        require(a < 0 and t["S_hi"] < 0, "reversed heat flow")
        lo, hi = log_interval(b/a)
        l, u = t["signed_L_lo"], t["signed_L_hi"]
        require(l < u < 0 and l*lo == u*hi == b-a, "negative signed mean")
    return row["layout"], t["Ch"], t["Cc"], t["Q"]


def check_fouling(row):
    text = dict(row)
    fixed = text.pop("fixed_factor", None)
    t = numbers(text, "U area C Rf G G_f N N_f clean fouled loss duty_loss specific_factor")
    g, f, r, c = t["G"], t["G_f"], t["Rf"], t["C"]
    n, m, clean, dirty = t["N"], t["N_f"], t["clean"], t["fouled"]
    require(t["U"] == F(1, 2) and c == 2 and g == t["U"]*t["area"] > 0
            and r >= 0 and 0 < f <= g, "conductance domain")
    require(1/f-1/g == r and n*c == g and m*c == f and m*(1+g*r) == n,
            "thermal resistance addition")
    require(clean*(1+n) == n and dirty*(1+m) == m
            and 0 < dirty <= clean < 1, "balanced effectiveness")
    require(t["loss"] == clean-dirty == n*g*r/((1+n)*(1+n+g*r))
            and t["duty_loss"] == 100*c*t["loss"], "duty penalty")
    k = t["specific_factor"]
    require(k >= 1 and 1/(k*g) + r/k == 1/g, "area-specific resistance")
    if r < 1/g:
        k = rational(fixed)
        require(k >= 1 and 1/(k*g) + r == 1/g, "fixed total resistance")
    else:
        require(fixed == "infeasible", "unattainable duty")
    return t["area"], r


def check_loss(row):
    require(type(row) is dict and all(type(row.get(k)) is int for k in "nmpq"),
            "integer powers")
    n, m, p, q = (row[k] for k in "nmpq")
    t = numbers({k: v for k, v in row.items() if k not in ("n", "m", "p", "q")},
                "s G_Rf cf pf cf_f pf_f cf_loss pf_loss")
    require(0 < n < m and p > q > 0, "power domain")
    s, r = t["s"], F(n, m)
    require(0 < s < 1 and q*(1+t["G_Rf"]) == p, "derating ratio")
    for suffix, k in (("", p), ("_f", q)):
        cf, pf = t["cf"+suffix], t["pf"+suffix]
        require(0 < pf < cf < 1, "effectiveness range")
        x, e = (1-cf)/(1-r*cf), 1-(1+r)*pf
        require(x*e == s**(2*k*m) and e == x*s**(2*k*n),
                "coupled effectiveness")
    for layout in ("cf", "pf"):
        require(t[layout]-t[layout+"_f"] == t[layout+"_loss"] > 0, "strict fouling loss")
    return n, m, p, q, s


CHECKS = {"means": (check_mean, 15), "designs": (check_design, 43),
          "violations": (check_violation, 3), "fouling": (check_fouling, 18),
          "losses": (check_loss, 12)}


def check_tables(data):
    require(set(data) == set(CHECKS) | {"dominance", "rounding"}, "missing or extra table")
    LAWS["check"](DOMINANCE["identity"])
    DOMINANCE["verify"](data["dominance"])
    ROUNDING["verify"](data["rounding"])
    for name, (check, count) in CHECKS.items():
        rows = data[name]
        require(type(rows) is list and len(rows) == count, f"wrong count in {name}")
        keys = {check(row) for row in rows}
        require(len(keys) == count, f"duplicate in {name}")
        if name == "violations":
            require(keys == {("parallel", 2, 2, 125), ("counter", 1, 2, 110),
                             ("counter", 4, 5, 600)}, "pinch coverage")


def unique(entries):
    result = dict(entries)
    require(len(entries) == len(result), "repeated key")
    return result


def reject(token):
    raise ValueError(f"non-integral JSON number {token}")


def load():
    return {p.stem: json.loads(p.read_bytes(), parse_float=reject, parse_constant=reject,
                               object_pairs_hook=unique)
            for p in sorted((ROOT / "certificates").glob("*.json"))}


if __name__ == "__main__":
    check_tables(load())
    print("Verified 10 thermal laws, 65 comparisons, 43 designs, 15 means, "
          "30 fouling cases and 4 counterexamples")
