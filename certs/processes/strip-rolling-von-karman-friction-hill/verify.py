"""Check the published claims directly. No generator or native imports."""

from fractions import Fraction as Q
from hashlib import sha256
import json


def check(condition, label):
    if not condition:
        raise ValueError(label)


def fields(record, names):
    check(type(record) is dict and set(record) == set(names.split()), "keys")


def sequence(values, size):
    check(type(values) is list and len(values) == size, "length")


def number(text):
    check(type(text) is str and 0 < len(text) <= 128, "rational string")
    check(all(ch in "-0123456789/" for ch in text), "rational spelling")
    try:
        value = Q(text)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError("bad rational") from exc
    check(str(value) == text, "non-canonical rational")
    return value


def read_values(record, names):
    return tuple(number(record[key]) for key in names.split())


def bite_cases(cases):
    sequence(cases, 7)
    drafts = [1, 2, Q(5, 2), 3, Q(45, 16), 1, 316]
    for i, row in enumerate(cases):
        fields(row, "radius draft mu cosine tangent2 margin self_entry small_angle_max geometric_max")
        r, d, m, c, t, margin, approx = read_values(
            row, "radius draft mu cosine tangent2 margin small_angle_max")
        check(d == drafts[i] and r == (3471 if i == 6 else 5), "bite geometry")
        check(m == (Q(5, 16) if i == 6 else 0 if i == 5 else Q(3, 4)), "coefficient")
        check(0 < d < 2*r and c*2*r == 2*r-d and (1+t)*c*c == 1, "angle")
        check(approx == m*m*r and t*r > d, "draft approximation")
        check(margin == (m*m-t)*(2*r-d)**2, "margin")
        check(row["self_entry"] is (t <= m*m), "entry classification")
        check(d < approx or margin < 0, "obstruction")
        sequence(row["geometric_max"], 2)
        a, b = map(number, row["geometric_max"])
        check(0 <= a <= b < 2*r and (b-a)*(1 << 64) <= 2*r, "enclosure")
        check((2*r-a)**2*(1+m*m) >= 4*r*r >= (2*r-b)**2*(1+m*m), "root")
        if i < 6:
            check(a == b == (2 if i < 5 else 0), "exact endpoint")
        else:
            check(a < b < d and (a*(1 << 64)/(2*r)).denominator == 1
                  and (b*(1 << 64)/(2*r)).denominator == 1, "adjacent endpoints")


def rolling(row, index):
    constant = index < 3
    fields(row, "radius width yield_pressure roll_speed half_angle_tangents from_exit gaps "
           "pressure neutral neutral_shear velocities flux forward_slip backward_slip "
           "cells force lower_force torque omega power plastic heat compliance flattened_radius"
           + (" Qp mean_law_force" if constant else ""))
    r, w, y, vr, C, rp = read_values(
        row, "radius width yield_pressure roll_speed compliance flattened_radius")
    check((r, w, y, vr, C) == (
        (2125, 3, 29, 425, Q(1, 10000)), (85, 1, 1, 1, Q(1, 128)),
        (Q(1573, 8), 1000, 970, 1573, Q(1, 45000)),
        (85, 2, 10, 17, Q(1, 5000)))[index], "pass inputs")
    n = row["neutral"]
    check(type(n) is int and n == (1 if constant else 3), "interior neutral plane")
    for key in ("half_angle_tangents", "from_exit", "gaps", "pressure", "velocities"):
        sequence(row[key], 2*n+1)
    sequence(row["cells"], 2*n)
    angles, x, h, p, v = ([number(t) for t in row[key]] for key in
                          ("half_angle_tangents", "from_exit", "gaps", "pressure", "velocities"))
    q, sf, sb, shear = read_values(row, "flux forward_slip backward_slip neutral_shear")
    check(h[-1] == (1888, 17, Q(1213, 200), 32)[index] and x[-1] == 0, "exit")
    mesh = ([Q(2, 9), Q(1, 13), 0] if index < 2 else
            [Q(1, 18), Q(1, 57), 0] if index == 2 else
            [Q(2, 9), Q(1, 6), Q(1, 8), Q(1, 13), Q(1, 19), Q(1, 37), 0])
    check(angles == mesh, "mesh")
    check(p[0] == p[-1] == y and p[n] == max(p), "pressure boundaries")
    check(v[0] < vr == v[n] < v[-1] and shear == 0, "neutral traction")
    check(sf == (h[n]-h[-1])/h[-1] == v[-1]/vr-1 > 0, "forward slip")
    check(sb == (h[0]-h[n])/h[0] == 1-v[0]/vr > 0, "backward slip")
    for i, gap in enumerate(h):
        radial = r - (gap-h[-1])/2
        check(radial > 0 and x[i]**2+radial**2 == r*r, "circular gap")
        check(angles[i]*(r+radial) == x[i], "half angle")
        check(gap*v[i] == q > 0, "volume flux")
    mu = [Q(5, 33) if index == 2 else Q(4, 5)]*2 if constant else [
        Q(485, 572), Q(18905, 21573), Q(1136, 1751),
        Q(129, 205), Q(375553, 519129), Q(12863, 14467)]
    d = h[0]-h[-1]
    check(2*x[0] <= mu[0]*(2*r-d), "bite")
    load = tangential = work = loss = 0
    for i, cell in enumerate(row["cells"]):
        names = "mu dx speed shear work heat"
        fields(cell, names)
        m, dx, u, tau, W, D = read_values(cell, names)
        j = i + 1
        check(m == mu[i] and dx == x[i]-x[j] > 0 and h[i] > h[j], "cell geometry")
        check((p[j]-p[i])*(n-i-Q(1, 2)) > 0, "strict hill")
        check(v[i] < u < v[j] and u*(h[i]+h[j]) == 2*q, "cell velocity")
        check(2*abs(tau) == m*(p[i]+p[j]) and tau*(vr-u) > 0, "Coulomb traction")
        # Balance longitudinal compressive resultants, without marching.
        thrust = h[j]*(p[j]-y) - h[i]*(p[i]-y)
        check(2*thrust == (p[i]+p[j])*(h[j]-h[i]) + 4*tau*dx, "slab balance")
        check(W == w*y*u*(h[i]-h[j]) > 0, "plastic power")
        check(D == 2*w*dx*abs(tau)*abs(vr-u) > 0, "frictional power")
        work += W
        loss += D
        load += dx*(p[i]+p[j])/2
        tangential += tau*dx
    F, lower, T, omega, P, W, D = read_values(row, "force lower_force torque omega power plastic heat")
    check(F == w*load and lower == y*w*x[0] < F < w*x[0]*p[n], "force bounds")
    check(0 < T == r*w*tangential < max(mu)*F*r, "torque bounds")
    check(omega*r == vr and (W, D) == (work, loss) and 2*T*omega == P == W+D, "energy")
    check(rp > r and (rp-r)*w*d == r*C*F, "radius update")
    if constant:
        factor, law = read_values(row, "Qp mean_law_force")
        check((factor-1)*(h[0]+h[-1]) == mu[0]*x[0] and law == lower*factor > lower,
              "mean pressure law")
        check((F == law) == (index != 1), "scope of mean pressure law")


def flattening(cases):
    sequence(cases, 3)
    for i, row in enumerate(cases):
        names = ("radius draft yield_pressure mu compliance exit_gap threshold length "
                 "mean_pressure elastic_pressure radius_update quadratic_residual")
        fields(row, names + " obstructed")
        r, d, y, m, C, h, limit, L, p, cap, rp, residual = read_values(row, names)
        check((r, d, y, m, C, h, L) ==
              (197, 4, 4, Q(1, 4), Q(21, 788), (Q(1, 2), Q(5, 8), 5)[i], 56), "gauge data")
        check((p-y)*(2*h+d) == y*m*L, "mean pressure")
        check((r+r*C*L*cap/d)*d == L*L+d*d/4, "elastic limit")
        check((rp-r)*d == r*C*L*p and rp > r, "flattening")
        check(2*limit+d == r*C*y*m and row["obstructed"] is (h <= limit), "minimum gauge")
        check(residual == L*L+d*d/4-rp*d, "contact residual")
        if h <= limit:
            check(p > cap and residual < 0 and r*C*y*m/(2*h+d) >= 1, "obstructed")
        else:
            check(residual == 0 and p == cap, "compatible contact")


def decode(word):
    check(0 < word >> 23 < 255, "expected a positive normal")
    return Q(2)**((word >> 23) - 150) * ((1 << 23) + word % (1 << 23))


def rounding(row):
    fields(row, "radius draft mu cleared_margin rounded_margin bits")
    r, d, m = row["radius"], row["draft"], number(row["mu"])
    check(type(r) is type(d) is int and (r, d, m) == (3471, 316, Q(5, 16)), "witness")
    exact = (1+m*m)*(2*r-d)**2 - (2*r)**2
    check(type(row["cleared_margin"]) is int and
          row["cleared_margin"] == exact*m.denominator**2 == -28, "exact sign")
    trace = row["bits"]
    fields(trace, "radius draft mu diameter ratio cosine cosine2 sine2 mu2 drive margin")

    def nearest(key, value):
        text = trace[key]
        check(type(text) is str and len(text) == 8, "binary32 spelling")
        word = int(text, 16)
        check(f"{word:08x}" == text, "hexadecimal")
        y = decode(word)
        low, high = decode(word-1)+y, decode(word+1)+y
        check(low < 2*value < high if word % 2 else low <= 2*value <= high, "nearest even")
        return y

    check(nearest("radius", r) == r and nearest("draft", d) == d and nearest("mu", m) == m,
          "input rounding")
    diameter = nearest("diameter", 2*r)
    c = nearest("cosine", 1-nearest("ratio", d/diameter))
    cc = nearest("cosine2", c*c)
    pull = nearest("drive", nearest("mu2", m*m)*cc)
    delta = nearest("margin", pull-nearest("sine2", 1-cc))
    check(delta == number(row["rounded_margin"]) == Q(1, 1 << 24) > 0, "rounded sign")


def validate(key, data):
    if key == "bite":
        bite_cases(data)
    elif key == "binary32":
        rounding(data)
    elif key == "constant":
        sequence(data, 3)
        for index, row in enumerate(data):
            rolling(row, index)
    elif key == "profile":
        rolling(data, 3)
    elif key == "gauge":
        flattening(data)
    else:
        raise ValueError("unknown certificate")


def parse(key, raw):
    data = json.loads(raw)
    check(raw == (json.dumps(data, indent=2, sort_keys=True)+"\n").encode(), "canonical bytes")
    validate(key, data)


def main():
    sums = b""
    for key in ("binary32", "bite", "constant", "gauge", "profile"):
        path = "certificates/" + key + ".json"
        with open(path, "rb") as file:
            raw = file.read()
        parse(key, raw)
        sums += (sha256(raw).hexdigest() + "  " + path + "\n").encode()
    with open("SHA256SUMS", "rb") as file:
        check(file.read() == sums, "manifest")
    print("Verified bite, binary32 reversal, four rolling passes and three gauge cases")


if __name__ == "__main__":
    main()
