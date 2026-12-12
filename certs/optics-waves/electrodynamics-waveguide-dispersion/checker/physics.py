"""Check dispersion, field integrals and wavefront bounds from their defining equations."""

from copy import deepcopy
from fractions import Fraction as Q
import struct


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def fields(obj, names):
    require(type(obj) is dict and obj.keys() == set(names.split()), "unexpected fields")


def rational(s):
    require(type(s) is str, "expected a string")
    try:
        x = Q(s)
    except ZeroDivisionError as exc:
        raise ValueError("zero denominator") from exc
    require(str(x) == s, "unreduced rational")
    return x


def read(row, names):
    return tuple(rational(row[k]) for k in names.split())


def _forward(row, k, cut, delta, c, eta, h2, polarisations):
    kc, z, vp, vg, te, tm, rv, rz = read(
        row, "kc kz vp vg zte ztm velocity_residual impedance_residual")
    require(kc > 0 and kc*kc == cut and 0 < z < k and z*z == delta, "wrong positive root")
    require(vp > c > vg > 0 and te > eta > tm > 0, "speed or impedance order")
    # Phase fronts satisfy z vp = c k. Differentiate (omega/pi)^2 = c^2(z^2 + cut).
    require(z*vp == c*k and k*vg == c*z, "phase or dispersion derivative")
    require(z*te == eta*k and k*tm == eta*z, "impedance definition")
    require(rv == vp*vg - c*c == 0 and rz == te*tm - eta*eta == 0, "duality residual")
    fields(row["flow"], polarisations)
    for pol, f in row["flow"].items():
        names = "et2 ez2 hz2 energy power"
        fields(f, names)
        et2, ez2, hz2, u, power = read(f, names)
        require(min(ez2, hz2) >= 0 and min(et2, u, power) > 0, "negative norm or zero flow")
        if pol == "TE":
            require(ez2 == 0 and delta*hz2 == cut*h2, "TE field integral")
            impedance = te
        else:
            require(hz2 == 0 and k*k*ez2 == cut*eta*eta*h2, "TM field integral")
            impedance = tm
        # Check magnetic and electric energies separately, and compute
        # P from E rather than from the H normalisation used in construction.
        require(2*c*u == eta*(h2 + hz2), "magnetic energy")
        require(2*c*eta*u == et2 + ez2, "electric energy")
        require(2*power*impedance == et2 and power == u*vg, "Poynting or energy velocity")


def _pair(pair):
    require(type(pair) is list and len(pair) == 2, "expected a quadratic field element")
    return tuple(map(rational, pair))


def _decay(row, k, delta, eta, h2, polarisations):
    alpha2 = rational(row["alpha2"])
    require(alpha2 == -delta > 0, "nondecaying branch")

    def multiply(u, v):
        # s = i alpha and s^2 = delta < 0
        return u[0]*v[0] + delta*u[1]*v[1], u[0]*v[1] + u[1]*v[0]

    te, tm = _pair(row["zte"]), _pair(row["ztm"])
    require(multiply(te, (0, 1)) == (eta*k, 0), "TE below cutoff")
    require(multiply(tm, (k, 0)) == (0, eta), "TM below cutoff")
    require(te[0] == tm[0] == 0 and multiply(te, tm) == (eta*eta, 0), "reactive impedance")
    fields(row["flux"], polarisations)
    for pol, pair in row["flux"].items():
        power = _pair(pair)
        impedance = te if pol == "TE" else tm
        require(power[0] == 0 and multiply(power, (2, 0)) == multiply(impedance, (h2, 0)),
                "nonzero mean flux or incorrect reactive power")


def _dispersion(row):
    basic = "kind m n a b k0 kc2 kz2"
    extra = {"forward": " kc kz vp vg zte ztm velocity_residual impedance_residual flow",
             "decay": " alpha2 zte ztm flux", "cutoff": ""}
    kind = row["kind"]
    require(kind in extra, "unknown dispersion branch")
    fields(row, basic + ("" if kind == "cutoff" else " c eta h2") + extra[kind])
    m, n = row["m"], row["n"]
    require(type(m) is int and type(n) is int and min(m, n) >= 0 and m+n > 0,
            "invalid mode index")
    a, b, k, cut, delta = read(row, "a b k0 kc2 kz2")
    require(min(a, b, k, cut) > 0, "nonpositive parameter")
    require(cut*(a*b)**2 == (m*b)**2 + (n*a)**2, "transverse eigenvalue")
    require(delta + cut == k*k, "dispersion")
    if kind == "cutoff":
        require(delta == 0, "false cutoff")
        return
    c, eta, h2 = read(row, "c eta h2")
    require(min(c, eta, h2) > 0, "nonpositive medium parameter or field norm")
    polarisations = "TE TM" if m and n else "TE"
    if kind == "forward":
        _forward(row, k, cut, delta, c, eta, h2, polarisations)
    else:
        _decay(row, k, delta, eta, h2, polarisations)


def _cone(row):
    fields(row, "kind c flux_pq right left")
    c, flux = read(row, "c flux_pq")
    # In e_t the p q_z and q p_z terms both have coefficient c.
    # The two p r terms cancel. The coefficient in j_z must be -c.
    require(c > 0 and c + flux == 0, "local conservation")
    for side, sign in (("right", -1), ("left", 1)):
        forms = row[side]
        require(type(forms) is list and len(forms) == 2, "two squares required")
        for form in forms:
            require(type(form) is list and len(form) == 3
                    and all(type(x) is int for x in form), "bad linear form")
        # Compare all coefficients of c A^T A with 2(ce +/- j).
        for i in range(3):
            for j in range(3):
                value = c * sum(f[i]*f[j] for f in forms)
                expected = c if i == j else sign*flux if {i, j} == {0, 1} else 0
                require(value == expected, "wavefront quadratic form")


def _rounding(row):
    fields(row, "kind bits gap x y kc k0 exact stored square cut difference cause")
    bits, gap = row["bits"], row["gap"]
    require(type(bits) is int and bits in (32, 64) and type(gap) is int and 0 < gap <= 54,
            "unsupported precision or offset")
    kc, k, exact, stored, square, cut, diff = read(
        row, "kc k0 exact stored square cut difference")
    x, y = read(row, "x y")
    require(x > 0 and y >= 0 and x*x + y*y == kc*kc, "incorrect transverse triple")
    require(0 < kc < k and (k-kc)*2**gap == kc, "invalid near-cutoff pair")
    require(exact == (k-kc)*(k+kc) > 0, "exact sign")
    codec = struct.Struct(">f" if bits == 32 else ">d")

    def store(x):
        return codec.unpack(codec.pack(float(x)))[0]

    try:
        f, a, b = store(k), store(x), store(y)
        p, q = store(f*f), store(store(a*a) + store(b*b))
        d = store(p-q)
    except OverflowError as exc:
        raise ValueError("out-of-range witness") from exc
    # Fraction compares a float by its exact ratio. Only this experiment uses floats.
    require((f, p, q, d) == (stored, square, cut, diff), "hardware rounding")
    if diff < 0:
        require(y > 0 and row["cause"] == "transverse", "false negative classification")
    elif diff > 0:
        require(row["cause"] == "positive", "missing positive control")
    else:
        require(row["cause"] == ("input" if stored == kc else "product"), "rounding stage")


def verify(row):
    require(type(row) is dict and type(row.get("kind")) is str, "invalid record")
    if row["kind"] == "cone":
        _cone(row)
    elif row["kind"] == "rounding":
        _rounding(row)
    else:
        _dispersion(row)


def mutations(row):
    """Leave selected identities intact while breaking their physical premises."""
    kind = row["kind"]
    if kind == "forward":
        yield dict(row, vp=row["vg"], vg=row["vp"])
        yield dict(row, zte=row["ztm"], ztm=row["zte"])
        yield dict(row, kz=str(-Q(row["kz"])))
        bad = deepcopy(row)
        for name in ("power", "energy"):
            bad["flow"]["TE"][name] = str(2 * Q(bad["flow"]["TE"][name]))
        yield bad
        bad = deepcopy(row)
        if "TM" in bad["flow"]:
            del bad["flow"]["TM"]
        else:
            bad["flow"]["TM"] = bad["flow"]["TE"]
        yield bad
    elif kind == "decay":
        yield dict(row, alpha2=row["kz2"])
        yield dict(row, zte=["1", row["zte"][1]])
        yield dict(row, kind="cutoff")
        bad = deepcopy(row)
        bad["flux"]["TE"][0] = "1"
        yield bad
    elif kind == "cutoff":
        yield dict(row, kz2="1")
        yield dict(row, m=0, n=0, kc2="0")
    elif kind == "cone":
        yield dict(row, right=row["left"], left=row["right"])
        yield dict(row, flux_pq=row["c"])
    else:
        yield dict(row, exact=row["difference"] if row["difference"] == "0" else "0")
        yield dict(row, cause="input" if row["cause"] != "input" else "positive")
