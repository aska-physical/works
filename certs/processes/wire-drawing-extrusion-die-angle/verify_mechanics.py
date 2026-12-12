"""Check the fixed mechanical witnesses without loading the producer."""

from fractions import Fraction as F
import json
import sys


def require(condition, name):
    if not condition:
        raise ValueError(name)


def compare(received, name, **expected):
    # Serialisation distinguishes integer inputs from rational outputs and flags.
    require(json.dumps(received, sort_keys=True) ==
            json.dumps(expected, sort_keys=True, default=str), name)


def check_angles(row, wire):
    strain, mu, k = F(1, 2), F(1, 32), F(1)
    a = F(1, 8)
    require(k * a**2 == mu * strain, "stationarity")
    optimum = strain + 2 * k * a
    compare(row, "die parameters", mu=mu, k=k, friction_slope=-k,
            redundant_slope=k, gap_coefficients_ascending=[k*a**2, -2*k*a, k],
            minimum=row["minimum"], shallow=row["shallow"], steep=row["steep"])
    for role, t in (("minimum", a), ("shallow", F(1, 64)), ("steep", F(1, 2))):
        gap = k * (t - a)**2 / t
        require((optimum + gap < 1) if t == a else (optimum + gap > 1), role)
        extra = {} if t == a else {"excess_over_minimum": gap}
        compare(row[role], role, alpha=t, homogeneous=strain, friction=k*a**2/t,
                redundant=k*t, total=optimum + gap, **extra)

    # For 9 to 7 the odd series has term 1 / (2 (2j+1) 64^j).
    low = sum(F(1, 2*(2*j + 1)*64**j) for j in range(14))
    high = low + F(1, 58 * 63 * 64**13)

    def endpoint(text):
        numerator, denominator = text.split("/")
        return F(int(numerator), int(denominator))

    left, right = map(endpoint, wire["optimum"])
    step = F(1, 10**18)
    require(0 < left < right and left % step == right % step == 0, "angle grid")
    require(left**2 <= low / 32 < (left + step)**2, "lower root")
    require((right - step)**2 <= high / 32 < right**2, "upper root")
    compare(wire, "diameter witness", diameters=[9, 7], reduction=F(32, 81),
            mu=mu, k=k, z=F(1, 8), terms=14, strain=[low, high],
            optimum=[left, right], minimum_work=[low + 2*left, high + 2*right])


def check_back(row):
    b, q = F(1, 4), F(16, 25)
    # Solve for pressure first. The mean follows from axial force balance.
    def pressure(x):
        return (2 - b) * x - 1

    profile = []
    for x in (F(1), F(81, 100), q):
        p = pressure(x)
        require(0 < p < 2*x - 1, "loss of contact")
        profile.append(dict(area_ratio=x, pressure=p, free_pressure=2*x - 1,
                            stress=1 - p, free_stress=2*(1 - x)))
    mean = (q*(1 - pressure(q)) - b) / (2*(1 - q))
    trial = F(9, 16)
    require(pressure(trial) < 0 < 2*trial - 1, "tensile reversal")
    compare(row, "back pull", B=F(1), back=b, profile=profile, mean_pressure=mean,
            free_mean_pressure=q, maximum_reduction=1 - 1/(2 - b),
            free_maximum_reduction=F(1, 2),
            obstruction=dict(area_ratio=trial, free_stress=2*(1 - trial),
                             required_stress=1 - pressure(trial)))


def check_draft(row):
    # Evaluate the full solution at each station from the initial back pull.
    def stress(d):
        return 3 - F(29*d, 100)

    stages = []
    for d, f in ((10, 9), (9, 8), (8, 7)):
        delta = stress(f) - stress(d)
        require(delta > 0 and stress(f) < 1, "inadmissible pass")
        stages.append(dict(diameters=[d, f], reduction=F(d*d - f*f, d*d),
                           speeds=[F(200, d*d), F(200, f*f)],
                           lengths=[F(500, d*d), F(500, f*f)],
                           back=stress(d), draw=stress(f), exit_pressure=1 - stress(f),
                           power=200*delta, work=500*delta))
    total = stress(7) - stress(10)
    compare(row, "schedule", B=F(1, 2), passes=stages, flux=F(200), volume=F(500),
            reduction=F(51, 100), power=200*total, work=500*total)


def check_extrusion(row):
    die, shear = F(3, 2), F(1, 8)
    rows = []
    for length in (0, 5, 10, 20):
        x = F(length, 30)
        # Horner form through degree 20 with two bounds for the remaining tail.
        low, high = F(0), 1 / (1 - x/22)
        for i in range(21, 0, -1):
            low, high = 1 + x*low/i, 1 + x*high/i
        direct = die + shear * F(10*length, 25)
        if length:
            require(die < direct < die*low < die*high, "extrusion separation")
        rows.append(dict(length=length, length_ratio=F(length, 10), direct=direct,
                         indirect=die, direct_exponential=[die*low, die*high]))
    compare(row, "extrusion", B=F(1, 2), area_ratio=F(4, 9), diameter=10,
            mu_container=shear/die, die_pressure=die, constant_shear=shear, rows=rows)


def verify(path):
    with open(path, "rb") as source:
        raw = source.read()
    data = json.loads(raw)
    require(raw == (json.dumps(data, indent=2, sort_keys=True, allow_nan=False)
                    + "\n").encode(), "non-canonical JSON")
    require(set(data) == {"prescribed_strain", "wire", "back_pull", "draft",
                          "extrusion"}, "sections")
    check_angles(data["prescribed_strain"], data["wire"])
    check_back(data["back_pull"])
    check_draft(data["draft"])
    check_extrusion(data["extrusion"])


if __name__ == "__main__":
    try:
        require(len(sys.argv) <= 2, "expected at most one certificate path")
        verify(sys.argv[1] if len(sys.argv) == 2 else "certificates/mechanics.json")
    except (ArithmeticError, AttributeError, LookupError, OSError, RecursionError,
            TypeError, ValueError) as error:
        print("rejected", error, file=sys.stderr)
        sys.exit(1)
    print("verified mechanics")
