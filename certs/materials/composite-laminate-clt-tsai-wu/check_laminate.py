"""Independent component, equilibrium, minor and polynomial checks for CLT."""

from fractions import Fraction as F
from itertools import product

from clt import Material, require
from laminate import COOLING, THICKNESS, mirror, schedules, specification, uniform


def rotation(angle):
    if isinstance(angle, tuple):
        u, v = angle
        scale = (u*u + v*v)**2
        p = F((u*u-v*v)**2, scale)
        r = F(2*u*v*(u*u-v*v), scale)
    elif angle in (0, 90):
        p, r = F(int(angle == 0)), F(0)
    else:
        require(angle in (-45, 45), "unknown fibre angle")
        p, r = F(1, 2), F(1, 2) if angle > 0 else F(-1, 2)
    require(r*r == p*(1-p), "inconsistent direction products")
    return p, 1-p, r


def reduced(m):
    # Invert the normal compliance block explicitly.
    s, t, u = 1/m.e1, 1/m.e2, -m.nu12/m.e1
    det = s*t-u*u
    require(s > 0 and det > 0 and m.g12 > 0, "unstable compliance")
    return t/det, s/det, -u/det, m.g12


def rotated(constants, angle):
    a, b, c, g = constants
    p, q, r = rotation(angle)
    xx = a*p*p + b*q*q + 2*(c+2*g)*p*q
    yy = a*q*q + b*p*p + 2*(c+2*g)*p*q
    xy = (a+b-4*g)*p*q + c*(p*p+q*q)
    xs = ((a-c-2*g)*p - (b-c-2*g)*q)*r
    ys = ((a-c-2*g)*q - (b-c-2*g)*p)*r
    ss = (a+b-2*c)*p*q + g*(p-q)**2
    return [[xx, xy, xs], [xy, yy, ys], [xs, ys, ss]]


def check_face(ply, z, state, stress):
    """Check the compliance law in local axes, return global stress."""
    s1, s2, shear = stress
    m = ply.material
    p, q, r = rotation(ply.angle)
    x, y, gamma = [state[i]+z*state[i+3] for i in range(3)]
    e1 = (s1-m.nu12*s2)/m.e1 + m.alpha1*COOLING
    e2 = s2/m.e2 - m.nu12*s1/m.e1 + m.alpha2*COOLING
    require(e1 == p*x + q*y + r*gamma and e2 == q*x + p*y - r*gamma,
            "normal strain mismatch")
    require(shear/m.g12 == 2*r*(y-x)+(p-q)*gamma, "shear strain mismatch")
    return [p*s1 + q*s2 - 2*r*shear, q*s1 + p*s2 + 2*r*shear,
            r*(s1-s2)+(p-q)*shear]


def reference(plies, data=None):
    """Integrate with centred moments. Stress varies linearly within a ply."""
    k = [[F(0)] * 6 for _ in range(6)]
    loads = [F(0)] * 6
    residual = [F(0)] * 6
    z = -sum(p.thickness for p in plies)/2
    bounds = [z]
    rotated_plies = []
    for layer, ply in enumerate(plies):
        t = ply.thickness
        centre = z + t/2
        moments = (t, t*centre, t*centre**2 + t**3/12)
        qbar = rotated(reduced(ply.material), ply.angle)
        rotated_plies.append(qbar)
        p, q, r = rotation(ply.angle)
        a1, a2, _ = ply.material.expansion
        alpha = [p*a1+q*a2, q*a1+p*a2, 2*r*(a1-a2)]
        for i in range(6):
            row = qbar[i % 3]
            beta = sum(x*y for x, y in zip(row, alpha))
            loads[i] += COOLING*beta*moments[i//3]
            for j in range(6):
                k[i][j] += row[j % 3]*moments[i//3+j//3]
        if data is not None:
            lo, hi = data["face_stresses"][layer]
            left = check_face(ply, z, data["state"], lo)
            right = check_face(ply, z+t, data["state"], hi)
            for i, (l, h) in enumerate(zip(left, right)):
                force = t*(l+h)/2
                residual[i] += force
                residual[i+3] += centre*force + t*t*(h-l)/12
        z += t
        bounds.append(z)
    if data is not None:
        require(data["z"] == bounds and data["delta_t"] == COOLING, "geometry or cooling")
        require(data["abd"] == k and data["thermal"] == loads, "resultant integration")
        require(residual == [0]*6, "non-zero free force or moment")
        require([sum(a*b for a, b in zip(row, data["state"], strict=True))
                 for row in k] == loads, "equilibrium mismatch")
        if "qbar" in data:
            require(data["qbar"] == rotated_plies, "incorrect transformed stiffness")
    return k


def determinant(matrix):
    # Independent Laplace expansion is inexpensive at dimension six.
    if len(matrix) == 1:
        return matrix[0][0]
    return sum((-1)**j * x * determinant([row[:j]+row[j+1:] for row in matrix[1:]])
               for j, x in enumerate(matrix[0]) if x)


def check_universal_identities():
    # The reflected first moment cancels for arbitrary endpoints. Each
    # variable occurs with degree at most two. Include a central ply too.
    for a, b in product(range(3), repeat=2):
        require((b*b-a*a) + ((-a)**2-(-b)**2) == 0, "reflected first moment")
        require(a*a - (-a)**2 == 0, "central ply")
    # The two cross-ply identities below have degree at most two in each
    # stiffness and at most one in each expansion. An interpolation grid
    # therefore checks every coefficient. The common factors t and ΔT drop out.
    for a, b, c, x, y in product(range(3), range(3), range(3), range(2), range(2)):
        w1, w2 = a*x+c*y, c*x+b*y
        p, h = a+b+2*c, a+b-2*c
        require(4*p*h - 3*(b-a)**2 == (a-b)**2 + 16*(a*b-c*c), "saddle determinant")
        require(p*(w2-w1) - (b-a)*(w1+w2) == 2*(a*b-c*c)*(y-x), "saddle numerator")
    # Isotropy is linear in the four independent components of Q.
    for j in range(4):
        basis = [int(i == j) for i in range(4)]
        terms = [rotated(basis, angle) for angle in (0, 45, -45, 90)]
        isotropy([[sum(q[i][k] for q in terms) for k in range(3)] for i in range(3)])


def isotropy(a):
    require(a[0][0] == a[1][1] and a[0][2] == a[1][2] == 0
            and 2*a[2][2] == a[0][0]-a[0][1], "membrane anisotropy")


def coupling(k):
    return [x for row in k[:3] for x in row[3:]]


def check_symmetry(plies, data):
    require(plies == plies[::-1], "asymmetric schedule")
    z = data["z"]
    require(z == [-h for h in reversed(z)], "unpaired interfaces")
    require(not any(coupling(data["abd"])), "non-zero coupling")
    require(not any(data["thermal"][3:]) and not any(data["state"][3:]),
            "thermal moment or curvature")


def check_cross(plies, data, matched):
    a, b, c, _ = reduced(plies[0].material)
    x, y, _ = plies[0].material.expansion
    t = THICKNESS
    k = data["abd"]
    require(k[0][3] == -k[1][4] == (b-a)*t*t/2 != 0, "cross-ply coupling")
    det = a*b-c*c
    bend = 12*COOLING*det*(y-x) / (t*((a-b)**2 + 16*det))
    require(data["state"][3:] == [bend, -bend, 0] and (bend == 0) == matched,
            "incorrect cross-ply curvature")


def check_order(record):
    first = reference(mirror(uniform([0, 90])))
    second = reference(mirror(uniform([90, 0])))
    ratios = [k[3][3]/k[4][4] for k in (first, second)]
    require(record == {"outer_0": first, "outer_90": second, "ratios": ratios},
            "stacking order mismatch")
    require(first[:3] == second[:3] and ratios == [F(47, 9), F(9, 47)],
            "bending inversion")


def check_unstable(record):
    require(set(record) == {"examples"} and len(record["examples"]) == 2, "unstable cases")
    for case, nu in zip(record["examples"], (F(1, 2), F(3, 5))):
        constants = [F(10000), F(40000), nu, F(4000), F(0), F(0)]
        e1, e2 = constants[:2]
        det = 1/(e1*e2) - (nu/e1)**2
        require(case == {"constants": constants, "compliance_minor": det,
                         "poisson_product": 1-e1*e2*det} and det <= 0,
                "incorrect compliance obstruction")
        try:
            Material(*constants)
        except ValueError as exc:
            require(str(exc) == "unstable normal compliance", "wrong rejection")
        else:
            raise ValueError("accepted unstable orthotropy")


def check_schedule(name, plies, data, minors):
    fields = {"schedule", "z", "delta_t", "abd", "thermal", "state", "face_stresses"}
    if name == "ply_rotation_and_integration":
        fields.add("qbar")
    require(set(data) == fields and data["schedule"] == [specification(p) for p in plies],
            "invalid schedule")
    require(len(data["face_stresses"]) == len(plies), "incorrect face count")
    k = reference(plies, data)
    dets = [determinant([row[:i] for row in k[:i]]) for i in range(1, 7)]
    require(dets == minors and min(dets) > 0, "Sylvester test")
    if name in ("mirror_symmetry", "quasi_isotropic_membrane"):
        check_symmetry(plies, data)
    if name == "quasi_isotropic_membrane":
        isotropy(k)
    if name in ("cross_ply_saddle", "matched_expansion"):
        check_cross(plies, data, name == "matched_expansion")
    if name == "thermal_mismatch":
        require(not any(coupling(k)) and any(data["thermal"][3:])
                and any(data["state"][3:]), "missing thermal mismatch")


def verify(records):
    stacks = schedules()
    check_universal_identities()
    require(set(records) == set(stacks) | {"laminate_stability", "stacking_order",
                                            "unstable_orthotropy"}, "CLT inventory")
    minors = records["laminate_stability"]
    require(set(minors) == set(stacks), "missing minor sequence")
    for name, plies in stacks.items():
        check_schedule(name, plies, records[name], minors[name])
    check_order(records["stacking_order"])
    check_unstable(records["unstable_orthotropy"])
