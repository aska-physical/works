"""Generate deterministic heat exchanger certificates, or check their exact bytes."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import runpy


ROOT = Path(__file__).resolve().parent
TERMS = 10


def exact(*inputs):
    if any(type(x) not in (int, F) for x in inputs):
        raise TypeError("only integers and rational numbers are supported")
    return tuple(map(F, inputs))


def log_piece(x):
    """Bound ln(x) for 1 <= x <= 2 by integrating a geometric series."""
    if type(x) is not F or not 1 <= x <= 2:
        raise ValueError("expected a reduced logarithm argument")
    z = (x - 1) / (x + 1)
    total, power = F(0), z
    for j in range(TERMS):
        total += 2 * power / (2*j + 1)
        power *= z*z
    tail = 2 * power / ((2*TERMS + 1) * (1 - z*z))
    return total, total + tail


def log_bounds(x):
    if type(x) not in (int, F) or x <= 0:
        raise ValueError("a positive rational ratio is required")
    x = F(x)
    if x < 1:
        low, high = log_bounds(1/x)
        return -high, -low
    k = 0
    while x > 2:
        k += 1
        x /= 2
    lo, hi = log_piece(x)
    a, b = log_piece(F(2))
    return k*a + lo, k*b + hi


def mean(a, b, ua):
    a, b, ua = exact(a, b, ua)
    if min(a, b, ua) <= 0:
        raise ValueError("positive gaps and conductance required")
    lo, hi = log_bounds(a/b)
    if a == b:
        lower = upper = a
    else:
        lower, upper = sorted(((a-b)/lo, (a-b)/hi))
    return dict(d1=a, d2=b, UA=ua, ln_lo=lo, ln_hi=hi,
                L_lo=lower, L_hi=upper, Q_lo=ua*lower, Q_hi=ua*upper,
                arithmetic_duty=ua*(a+b)/2)


def means():
    for a, b in ((20, 20), (40, 10), (31, 30), (120, 3), (4096, 1),
                 (F(35, 2), F(53, 4)), (20 + F(1, 2**21), 20),
                 (1 + F(1, 10**30), 1)):
        yield mean(a, b, 2)
        if a != b:
            yield mean(b, a, F(3, 4))


def terminals(layout, ch, cc, q):
    h, c = F(400), F(300)
    ch, cc, q = exact(ch, cc, q)
    ho, co = h - q/ch, c + q/cc
    d1, d2 = (h-co, ho-c) if layout == "counter" else (h-c, ho-co)
    hot = log_bounds(ho/h)
    cold = log_bounds(co/c)
    return dict(layout=layout, Ch=ch, Cc=cc, Q=q, h_in=h, c_in=c, h_out=ho,
                c_out=co, d1=d1, d2=d2, outlet_gap=ho-co,
                S_lo=ch*hot[0] + cc*cold[0], S_hi=ch*hot[1] + cc*cold[1])


def designs():
    for n in map(F, ("1/100", "1/3", "1", "2", "5", "25", "1000")):
        eps = n/(1+n)
        yield dict(**terminals("counter", 2, 2, 200*eps), Cr=F(1),
                   epsilon=eps, N_lo=n, N_hi=n)
    for ch, cc in ((1, 1), (1, 2), (3, 2), (5, 4), (2, 5)):
        r = F(min(ch, cc), max(ch, cc))
        for layout in ("counter", "parallel"):
            if layout == "counter" and r == 1:
                continue
            for factor in map(F, ("1/8", "1/2", "4/5", "99/100")):
                if layout == "counter":
                    eps = (1-factor)/(1-r*factor)
                    scale = 1-r
                else:
                    eps = (1-factor)/(1+r)
                    scale = 1+r
                a, b = log_bounds(1/factor)
                row = terminals(layout, ch, cc, 100*min(ch, cc)*eps)
                yield dict(**row, Cr=r, epsilon=eps, factor=factor,
                           N_lo=a/scale, N_hi=b/scale)


def violations():
    # Each specification conserves energy. The first two have positive net
    # entropy changes despite an inadmissible negative local driving force.
    for layout, ch, cc, q in (("parallel", 2, 2, 125),
                              ("counter", 1, 2, 110),
                              ("counter", 4, 5, 600)):
        row = terminals(layout, ch, cc, q)
        a, b = row["d1"], row["d2"]
        if a < 0 and b < 0:
            bounds = mean(-a, -b, 1)
            row.update(signed_L_lo=-bounds["L_hi"], signed_L_hi=-bounds["L_lo"])
        yield row


def fouling():
    for area in (2, 8, 20):
        u, c = F(1, 2), F(2)
        g = u*area
        for rf in map(F, ("0", "1/40", "1/8", "1/4", "1/2", "1")):
            f = g/(1+g*rf)
            clean, dirty = g/(g+c), f/(f+c)
            yield dict(U=u, area=F(area), C=c, Rf=rf, G=g, G_f=f,
                       N=g/c, N_f=f/c, clean=clean, fouled=dirty,
                       loss=clean-dirty, duty_loss=100*c*(clean-dirty),
                       specific_factor=1+g*rf,
                       fixed_factor=1/(1-g*rf) if g*rf < 1 else "infeasible")


def losses():
    # N_clean = -m*p ln(s), N_fouled = -m*q ln(s). The product G*Rf
    # is rational even when G and the added total resistance are not.
    for n, m in ((1, 2), (2, 3), (3, 5)):
        r = F(n, m)
        for p, q in ((2, 1), (5, 4)):
            for s in (F(1, 2), F(4, 5)):
                def values(k):
                    x, e = s**(k*(m-n)), s**(k*(m+n))
                    return (1-x)/(1-r*x), (1-e)/(1+r)

                cf, pf = values(p)
                cf_f, pf_f = values(q)
                yield dict(n=n, m=m, p=p, q=q, s=s, G_Rf=F(p, q)-1,
                           cf=cf, pf=pf, cf_f=cf_f, pf_f=pf_f,
                           cf_loss=cf-cf_f, pf_loss=pf-pf_f)


def tables():
    data = {fn.__name__: list(fn()) for fn in (means, designs, violations, fouling, losses)}
    for name in ("dominance", "rounding"):
        data[name] = runpy.run_path(str(ROOT / f"{name}.py"))["build"]()
    return data


def rational(obj):
    if type(obj) is not F:
        raise TypeError("expected rational number")
    return str(obj)


def files():
    outputs = {}
    for name, table in sorted(tables().items()):
        body = json.dumps(table, default=rational, indent=2, sort_keys=True, allow_nan=False)
        outputs[f"certificates/{name}.json"] = (body + "\n").encode("ascii")
    sums = "".join(f"{sha256(data).hexdigest()}  {path}\n" for path, data in outputs.items())
    return {**outputs, "SHA256SUMS": sums.encode("ascii")}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace tables and checksums")
    write = parser.parse_args().write
    outputs = files()
    directory = ROOT / "certificates"
    if write:
        directory.mkdir(exist_ok=True)
        for path, payload in outputs.items():
            (ROOT / path).write_bytes(payload)
    if set(directory.iterdir()) != {ROOT / p for p in outputs if p.endswith(".json")}:
        raise ValueError("unexpected certificate file set")
    for path, payload in outputs.items():
        if (ROOT / path).read_bytes() != payload:
            raise ValueError(f"regeneration mismatch in {path}")
    print(f"Reproduced {len(outputs)-1} certificate files and SHA256SUMS byte for byte")


if __name__ == "__main__":
    main()
