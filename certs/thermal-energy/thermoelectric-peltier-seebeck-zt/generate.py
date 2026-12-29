"""Construct exact SI examples and reproduce the complete certificate directory."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import runpy


ROOT = Path(__file__).resolve().parent


def module(s, r, t, m, v):
    if any(type(x) not in (int, F) for x in (s, r, t, m, v)):
        raise TypeError("module inputs must be integers or fractions")
    s, r, t, m, v = map(F, (s, r, t, m, v))
    if min(s, r, t) <= 0 or m <= 1 or not 0 <= v < 1/(m+1):
        raise ValueError("module parameters outside the positive-span family")
    # Parametrise (Th/Tc)^2 + (m^2-1) u^2 = m^2. This makes both
    # generator matching and the two zero-cooling currents rational.
    a = (m*m - 1) * v*v
    h = t * m * (1-a) / (1+a)
    u = 2*m*v / (1+a)
    d = h - t
    z = 2*(m*m - 1) / (h+t)
    k = s*s / (r*z)
    peak = s*t / r
    limit = z*t*t / 2
    low, high = peak*(1-u), peak*(1+u)
    economical = s*d / (r*(m-1))

    cooling = []
    currents = (low/2, low, economical, peak, (peak+high)/2, high, high+peak/4)
    for i in sorted(set(currents)):
        qc = s*t*i - r*i*i/2 - k*d
        work = i * (s*d + r*i)
        cooling.append(dict(I=i, Qc=qc, Qh=work+qc, power=work, COP=qc/work))

    generation = []
    for load in (F(1, 2), F(1), m, 2*m):
        i = s*d / (r*(1+load))
        power = i*i*r*load
        heat = s*h*i - r*i*i/2 + k*d
        generation.append(dict(ratio=load, I=i, power=power, Qh=heat,
                               Qc=heat-power, eta=power/heat))

    return dict(
        inputs=dict(S=s, R=r, K=k, Tc=t, Th=h),
        limits=dict(Z=z, ZT=m*m-1, m=m, span_max=limit, I_peak=peak,
                    Q_peak=k*(limit-d), I_low=low, I_high=high,
                    I_COP=economical, COP_max=(m*t-h)/(d*(m+1)),
                    P_max=(s*d)**2/(4*r), eta_max=d*(m-1)/(m*h+t),
                    Carnot=d/h),
        cooling=cooling, generation=generation,
    )


def modules():
    # These two modules are also swept in the native operating table.
    yield module(F(1, 25), F(3, 2), 300, F(5, 3), F(1, 4))
    yield module(F(1, 100), F(3, 4), 300, F(17, 15), 0)
    # v=0 gives a double root, where the best attainable cooling power is zero.
    for s, r, t in ((F(1, 20), F(2), F(300)), (F(1, 25), F(3, 2), F(273))):
        for m in (F(6, 5), F(4, 3), F(3, 2)):
            for v in (F(0), F(1, 5), F(1, 3)):
                yield module(s, r, t, m, v)


def couples():
    # Choose sqrt(rho*kappa) for each leg first. Both have units V/sqrt(K).
    for a, b in ((F(3, 1000), F(1, 250)), (F(1, 200), F(1, 300))):
        for kp, kn in ((F(3, 2), F(2)), (F(5, 4), F(7, 4))):
            rp, rn = a*a/kp, b*b/kn
            sp, sn = F(19, 100000), -F(21, 100000)
            optimum = a*kn / (b*kp)
            for scale in (F(1, 500), F(1, 1000)):
                for factor in (F(1, 2), F(1), F(3, 2)):
                    p, n = optimum*scale*factor, scale
                    kr = (kp*p + kn*n)*(rp/p + rn/n)
                    best = (a+b)**2
                    yield dict(kp=kp, kn=kn, rp=rp, rn=rn, Sp=sp, Sn=sn,
                               Ap_Lp=p, An_Ln=n, ratio=p/n, ratio_opt=optimum,
                               KR=kr, KR_min=best, Z=(sp-sn)**2/kr, Z_max=(sp-sn)**2/best)


def metals():
    lorenz = F(244, 10**10)
    for s in (F(5, 10**6), F(20, 10**6)):
        for sigma, t in ((F(10**7), F(300)), (F(5*10**7), F(350))):
            electronic = lorenz*sigma*t
            for lattice in (F(0), F(2), F(10)):
                bound = s*s/lorenz
                yield dict(S=s, sigma=sigma, T=t, L0=lorenz, ke=electronic, kL=lattice,
                           ZT=bound/(1+lattice/electronic), ceiling=bound)


def encode(record):
    return (json.dumps(record, default=str, indent=2, sort_keys=True) + "\n").encode("ascii")


def files():
    witness = runpy.run_path(str(ROOT / "rounding.py"))["make_witness"]()
    tables = dict(modules=list(modules()), couples=list(couples()),
                  metals=list(metals()), binary32=witness)
    data = {f"certificates/{name}.json": encode(rows) for name, rows in tables.items()}
    manifest = "".join(f"{sha256(data[path]).hexdigest()}  {path}\n" for path in sorted(data))
    return {**data, "SHA256SUMS": manifest.encode("ascii")}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace certificates and manifest")
    write = parser.parse_args().write
    data = files()
    if write:
        (ROOT / "certificates").mkdir(exist_ok=True)
        for name, payload in data.items():
            (ROOT / name).write_bytes(payload)
    if set((ROOT / "certificates").iterdir()) != {ROOT / p for p in data if p.endswith(".json")}:
        raise ValueError("unexpected certificate directory contents")
    for name, payload in data.items():
        if (ROOT / name).read_bytes() != payload:
            raise ValueError(f"byte mismatch in {name}")
    print("Four certificate tables and SHA256SUMS reproduced byte for byte")


if __name__ == "__main__":
    main()
