"""Orthotropic plane-stress Tsai–Wu envelopes and proportional load factors."""

from fractions import Fraction as F
from math import isqrt, lcm

from clt import Material, Ply, assemble, exact, interfaces, inverse, matvec, recover, require


def coefficients(strengths, f12):
    """Positive tensile, compressive and shear magnitudes in material axes."""
    xt, xc, yt, yc, s = map(exact, strengths)
    require(min(xt, xc, yt, yc, s) > 0, "non-positive strength")
    return [1/xt - 1/xc, 1/yt - 1/yc, 1/(xt*xc), 1/(yt*yc), 1/s**2, exact(f12)]


def terms(coeff, stress):
    """Return a and b in FI(t stress) = a t² + b t."""
    f1, f2, f11, f22, f66, f12 = map(exact, coeff)
    x, y, shear = map(exact, stress)
    return f11*x*x + f22*y*y + f66*shear**2 + 2*f12*x*y, f1*x + f2*y


def envelope(strengths, f12):
    strengths = list(strengths)
    coeff = coefficients(strengths, f12)
    scale = lcm(*(f.denominator for f in coeff))
    integer = [int(f*scale) for f in coeff]
    u, v, h, k, g, m = integer
    det = h*k - m*m
    record = dict(strengths=strengths, coefficients=coeff, scale=scale,
                  integer=integer, determinant=det)
    if det != 0:
        centre = [F(m*v-k*u, 2*det), F(m*u-h*v, 2*det), 0]
        record.update(centre=centre, level=1-sum(terms(coeff, centre)))
    if det <= 0:
        # Complete the square in x. On x = -m y / h the quadratic
        # coefficient is det/(h*scale). Orient the ray downhill at zero.
        x = F(-m, h)
        sign = -1 if u*x + v > 0 else 1
        ray = [sign*x, sign, 0]
        a, b = terms(coeff, ray)
        record.update(ray=ray, quadratic=a, linear=b)
    return record


def maximum_stress(strengths, stress):
    xt, xc, yt, yc, s = map(exact, strengths)
    require(min(xt, xc, yt, yc, s) > 0, "non-positive strength")
    x, y, shear = map(exact, stress)
    return max(x/xt, -x/xc, y/yt, -y/yc, abs(shear)/s)


# The polynomial and its isolating interval specify the root exactly.
_GRID = 2**24


def positive_root(a, b):
    """Isolate the unique positive root of a t² + b t - 1."""
    a, b = exact(a), exact(b)
    require(a > 0, "expected a positive quadratic coefficient")
    d = lcm(a.denominator, b.denominator)
    p, q = int(a*d), int(b*d)
    disc = q*q + 4*p*d
    root = isqrt(disc)
    if root*root == disc:
        return [F(root - q, 2*p)] * 2
    # Floor of the scaled root, using only integer divisions.
    lo = (isqrt(disc * _GRID**2) - q*_GRID) // (2*p)
    return [F(lo, _GRID), F(lo + 1, _GRID)]


_STRENGTHS = (1600, 900, 50, 200, 80)
_INTERACTION = F(-1, 240000)
_STACK = (0, 90, 90, 0)
_LOAD = (F(75, 172), F(4695, 172), 9, F(25, 4128), F(1105, 2064), F(1, 2))


def _plies():
    material = Material(135000, 10000, F(1, 4), 5000, 0, 0)
    return [Ply(material, angle, F(1, 8)) for angle in _STACK]


def _first_ply(coeff):
    plies = _plies()
    stiffness, _ = assemble(plies, 0)
    state = matvec(inverse(stiffness), _LOAD)
    boundaries = interfaces(plies)
    faces = []
    for i, ply in enumerate(plies):
        for z in boundaries[i:i+2]:
            stress = recover(ply, z, state, 0)
            a, b = terms(coeff, stress)
            faces.append(dict(ply=i+1, z=z, stress=stress, quadratic=a, linear=b,
                              root=positive_root(a, b)))
    # The governing root for this fixture is rational. Certify strict
    # separation from every other face before returning it.
    first = min(faces, key=lambda face: face["root"][0])
    lo, hi = first["root"]
    require(lo == hi and all(f is first or f["root"][0] > hi for f in faces),
            "first face was not isolated")
    m = plies[0].material
    return dict(angles=[p.angle for p in plies], thickness=plies[0].thickness,
                elasticity=[m.e1, m.e2, m.nu12, m.g12], delta_t=0,
                load=list(_LOAD), state=state, faces=faces, reserve_factor=lo,
                ply=first["ply"], z=first["z"])


def certificates():
    stable = envelope(_STRENGTHS, _INTERACTION)
    coeff = stable["coefficients"]
    x, y, shear = stress = [-720, -190, 72]
    box = dict(stress=stress, utilisation=maximum_stress(_STRENGTHS, stress),
               normal=sum(terms(coeff, [x, y, 0])), shear=sum(terms(coeff, [0, 0, shear])),
               index=sum(terms(coeff, stress)))
    return dict(tsai_wu_ellipsoid=stable,
                tsai_wu_singular=envelope(_STRENGTHS, F(-1, 120000)),
                tsai_wu_indefinite=envelope(_STRENGTHS, F(-1, 60000)),
                maximum_stress_box=box, first_ply_failure=_first_ply(coeff))


def _index(r, stress):
    """Independent evaluation in the integer representation."""
    u, v, h, k, g, m = r["integer"]
    x, y, t = stress
    return F(x*(u+h*x+m*y) + y*(v+k*y+m*x) + g*t*t, r["scale"])


def _check_envelope(r, interaction, sign):
    fields = {"strengths", "coefficients", "scale", "integer", "determinant"}
    if sign != 0:
        fields.update(("centre", "level"))
    if sign <= 0:
        fields.update(("ray", "quadratic", "linear"))
    require(set(r) == fields, "envelope fields")
    xt, xc, yt, yc, s = _STRENGTHS
    require(r["strengths"] == list(_STRENGTHS), "wrong strengths")
    u, v, h, k, g, m = r["integer"]
    d = r["scale"]
    require(all(type(i) is int for i in [u, v, h, k, g, m, d]) and min(d, h, k, g) > 0,
            "invalid cleared coefficients")
    require(r["coefficients"] == [F(i, d) for i in r["integer"]] and F(m, d) == interaction,
            "wrong coefficient scale or interaction")
    require(d == lcm(*(f.denominator for f in r["coefficients"])), "non-minimal scale")
    # The five free coefficients are fixed by the uniaxial intercepts.
    intercepts = [(xt, 0, 0), (-xc, 0, 0), (0, yt, 0), (0, -yc, 0), (0, 0, s), (0, 0, -s)]
    require(all(_index(r, p) == 1 for p in intercepts), "strength calibration failed")
    det = h*k - m*m
    require(det == r["determinant"] and (det > 0) - (det < 0) == sign, "wrong stability side")
    if sign != 0:
        # h times the scaled quadratic form is (hx+my)² + det y² + hg t².
        x, y, t = r["centre"]
        require(u+2*(h*x+m*y) == v+2*(m*x+k*y) == t == 0, "centre is not stationary")
        require(r["level"] == 1-_index(r, r["centre"]) > 0, "incorrect translated level")
    if sign <= 0:
        x, y, t = r["ray"]
        require(h*x + m*y == t == 0 and abs(y) == 1, "incorrect biaxial direction")
        require(r["quadratic"] == F(det, d*h) <= 0, "ray not unbounded")
        require(r["linear"] == F(u*x + v*y, d) <= 0, "wrong ray orientation")


def _check_faces(r, stable):
    require(set(r) == {"angles", "thickness", "elasticity", "delta_t", "load", "state",
                       "faces", "reserve_factor", "ply", "z"}, "first-ply fields")
    require(r["angles"] == [0, 90, 90, 0] and r["thickness"] == F(1, 8)
            and r["elasticity"] == [135000, 10000, F(1, 4), 5000] and r["delta_t"] == 0,
            "incorrect first-ply specimen")
    require(r["load"] == list(_LOAD) and len(r["faces"]) == 8, "incorrect laminate loading")
    stiffness, _ = assemble(_plies(), 0)
    require(matvec(stiffness, r["state"]) == r["load"], "load imbalance")
    factor = r["reserve_factor"]
    require(factor == 2, "wrong reserve factor")
    hits = []
    for j, face in enumerate(r["faces"]):
        require(set(face) == {"ply", "z", "stress", "quadratic", "linear", "root"},
                "face fields")
        ply = j//2
        z = F(ply - 2 + j%2, 8)
        require((face["ply"], face["z"]) == (ply+1, z), "wrong interface")
        # Check stress recovery in reverse through the local compliance.
        x, y, t = face["stress"]
        strain = [e + z*k for e, k in zip(r["state"][:3], r["state"][3:], strict=True)]
        ex, ey, gamma = strain
        local = strain if _STACK[ply] == 0 else [ey, ex, -gamma]
        require(local == [F(4*x-y, 540000), F(y, 10000)-F(x, 540000), F(t, 5000)],
                "incorrect material-axis stress")
        a, b = face["quadratic"], face["linear"]
        require(a > 0 and a+b == _index(stable, [x, y, t]) and a-b == _index(stable, [-x, -y, -t]),
                "wrong failure polynomial")
        lo, hi = face["root"]
        if lo == hi:
            require(lo > 0 and lo*(a*lo+b) == 1, "incorrect rational root")
        else:
            require(lo >= 0 and (lo*_GRID) % 1 == 0 and hi-lo == F(1, _GRID)
                    and lo*(a*lo+b) < 1 < hi*(a*hi+b), "incorrect root interval")
        index = _index(stable, [factor*x, factor*y, factor*t])
        require(index <= 1, "another face failed earlier")
        if index == 1:
            hits.append((ply+1, z))
    # The index is convex in z on each ply and in load at each face.
    require(hits == [(r["ply"], r["z"])] == [(4, F(1, 4))], "incorrect first face")


def verify(records):
    stable = records["tsai_wu_ellipsoid"]
    _check_envelope(stable, _INTERACTION, 1)
    _check_envelope(records["tsai_wu_singular"], F(-1, 120000), 0)
    _check_envelope(records["tsai_wu_indefinite"], F(-1, 60000), -1)
    box = records["maximum_stress_box"]
    require(set(box) == {"stress", "utilisation", "normal", "shear", "index"}, "box fields")
    x, y, t = box["stress"]
    require([x, y, t] == [-720, -190, 72]
            and box["utilisation"] == max(F(-x, 900), F(-y, 200), F(t, 80)) < 1,
            "wrong box")
    require(box["normal"] == _index(stable, [x, y, 0]) < 1
            and box["shear"] == _index(stable, [0, 0, t]) < 1
            and box["index"] == _index(stable, [x, y, t]) > 1, "missing joint failure")
    _check_faces(records["first_ply_failure"], stable)
