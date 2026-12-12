"""Check cleared identities directly, without evaluating the generating functions."""

from fractions import Fraction as Q


def require(condition, message):
    if not condition:
        raise ValueError(message)


def contact(section):
    t, c = section["theorems"], section["counterexamples"]
    materials = t["Composite compliance"]
    require(len(materials) == 3, "material coverage")
    for row in materials:
        e, v, g, w = map(Q, row["E1_nu1_E2_nu2"])
        modulus = Q(row["modulus"])
        require(min(e, g, modulus) > 0 and -1 < min(v, w) <= max(v, w) < Q(1, 2),
                "elastic domain")
        require(modulus * (g*(1-v*v) + e*(1-w*w)) == e*g, "reduced modulus")
    modulus = Q(materials[0]["modulus"])
    require(13 * modulus == 1500000, "reference solids")

    radii = t["Signed curvature and internal clearance"]
    seconds = [None, "10", "-103", "-103/20", "-5000000001/1000000000"]
    require([row["second"] for row in radii] == seconds, "radius coverage")
    for row in radii:
        a, r = Q(row["first"]), Q(row["radius"])
        require(a == 5 and r > 0, "positive reduced radius")
        if row["second"] is None:
            require(r == a, "plane")
        else:
            b = Q(row["second"])
            require((b > 0 or b < -a) and r*(a+b) == a*b, "signed curvature")
    for title, b in (("An exact fit has no finite effective radius", -5),
                     ("An undersized race gives negative curvature", -4)):
        row = c[title]
        curvature = Q(row["curvature"])
        require(row["rejected"] is True and Q(row["r1"]) == 5 and Q(row["r2"]) == b
                and curvature <= 0 and 5*b*curvature == 5+b, "inadmissible race")

    r = Q(radii[0]["radius"])
    point = t["Circular pressure and approach"]
    line = t["Line pressure and half-width"]
    factor, line_factor = Q(point["peak_over_mean"]), Q(line["pi_peak_over_mean"])
    length = Q(line["length"])
    require(2*factor == 3 and line_factor == 4 and length == 12, "pressure factors")
    for f, ball, roller in zip((Q(1, 2), 10, 80), point["cases"], line["cases"], strict=True):
        require(f == Q(ball["force"]) == Q(roller["force"]), "common applied load")
        a3, d3 = Q(ball["a_cubed"]), Q(ball["approach_cubed"])
        mean3, peak3 = Q(ball["pi_mean_cubed"]), Q(ball["pi_peak_cubed"])
        require(4*modulus*a3 == 3*f*r and 16*modulus**2*r*d3 == 9*f**2,
                "Hertz radius or approach")
        require(mean3*a3**2 == f**3 and peak3 == factor**3*mean3
                and peak3*r**2 == 6*f*modulus**2, "point pressure balance")
        b2 = Q(roller["pi_half_width_squared"])
        mean2, peak2 = Q(roller["mean_squared_over_pi"]), Q(roller["pi_peak_squared"])
        require(length*modulus*b2 == 4*f*r and 4*mean2*b2*length**2 == f**2,
                "line width or pressure balance")
        require(peak2 == line_factor**2*mean2 and peak2*length*r == f*modulus,
                "line peak pressure")

    # Each column is an arbitrary positive scaling, independent of the others.
    # On clearing powers, the total exponent must agree on both sides.
    scaling = t["Hertz scaling in force, radius and modulus"]
    for i in range(3):
        f, r, e = (int(i == j) for j in range(3))
        a, d, p, b, q = (scaling[field][i] for field in
                         ("a_cubed", "approach_cubed", "pi_peak_cubed",
                          "pi_half_width_squared", "pi_peak_squared"))
        require(e+a == f+r and d+3*r == 2*a and p+2*a == 3*f, "point exponents")
        require(b+e == f+r and q+b == 2*f, "line exponents")


def film(row, minimum, first, second):
    require(Q(row["minimum"]) == minimum and (row["rq1"], row["rq2"]) == (first, second),
            "surface data")
    ratio = Q(row["lambda_squared"])
    require(ratio*(first**2 + second**2) == minimum**2, "film ratio")
    require(row["positive_film"] is (minimum > 0), "film obstruction")
    regime = row["regime"]
    require((regime == "boundary" and 0 <= ratio < 1)
            or (regime == "mixed" and 1 <= ratio < 9)
            or (regime == "full EHL" and 9 <= ratio), "film regime")


def service(section):
    t, c = section["theorems"], section["counterexamples"]
    wear = t["Volume balance and wear depth"]
    area, k = wear["area"], Q(wear["K"])
    require(area == 25 and k * 100000 == 1, "wear inputs")
    data = [(500, 1000, 2000), (1000, 1000, 2000), (500, 2000, 2000),
            (500, 1000, 4000), (500, 0, 2000)]
    for row, (w, s, h) in zip(wear["cases"], data, strict=True):
        require((row["force"], row["distance"], row["hardness"]) == (w, s, h), "wear case")
        p, v, depth = (Q(row[field]) for field in ("pressure", "volume", "depth"))
        require(p*area == w and v == area*depth and v*h == k*w*s and depth*h == k*p*s,
                "Archard conservation")
    powers = t["Archard scaling"]
    for i in range(5):
        coeff, force, patch, travel, hardness = (int(i == j) for j in range(5))
        v, d = powers["volume"][i], powers["depth"][i]
        require(v+hardness == coeff+force+travel and patch+d == v, "wear exponents")

    zero = c["Zero hardness obstructs finite wear"]
    require(zero["H_V"] == 0 < Q(zero["K_W_s"]) == k*500*1000 and zero["rejected"] is True,
            "zero hardness obstruction")
    operations = [(20, 40, 1), (10, 20, 1), (20, 80, 2), (20, 0, 1)]
    for row, (fluidity, speed, mpa) in zip(t["Dimensionless Hersey number"], operations, strict=True):
        require(Q(row["viscosity"])*fluidity == 1 and row["frequency"] == speed
                and row["pressure"] == mpa*10**6, "operating conditions")
        target = 2 if speed else 0
        number = Q(row["Hersey"])
        require(number * 10**6 == target and row["pressure"] > 0
                and number*row["pressure"] == Q(row["viscosity"])*row["frequency"], "Hersey")
    grid = [(Q(h*10**9 + i, 10**9), 3, 4) for h in (5, 15) for i in range(-1, 2)]
    grid += [(h, 1, 1) for h in (1, 2, 5)]
    for row, inputs in zip(t["Film ratio partition"], grid, strict=True):
        film(row, *inputs)
    film(c["Zero film precludes fluid separation"], 0, 3, 4)
    smooth = c["Two smooth surfaces leave the ratio undefined"]
    require(smooth["roughness_squared"] == 0 and smooth["rejected"] is True, "smooth pair")

    ball, roller = t["Ball life under doubled load"], t["Roller life under doubled load"]
    for row, suffix, power in ((ball, "", 3), (roller, "_cubed", 10)):
        first, second, loss = (Q(row[name+suffix]) for name in
                               ("life", "at_double_load", "reduction"))
        require(first*7**power == second*14**power == 30**power and first == loss*second,
                "basic rating life")
    require(Q(ball["reduction"]) == 8 and
            Q(roller["reduction_cubed"]) == 1024 > roller["ten_cubed"] == 1000,
            "doubling penalty")
