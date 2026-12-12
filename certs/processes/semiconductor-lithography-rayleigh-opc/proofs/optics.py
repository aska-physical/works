"""Exact wafer-plane bounds, with independent checks of the proof coefficients."""

from fractions import Fraction as Q

SYSTEMS = (
    ("dry DUV", Q(193), Q(93, 100)),
    ("dry DUV ceiling", Q(193), Q(1)),
    ("immersion DUV", Q(193), Q(27, 20)),
    ("EUV", Q(27, 2), Q(33, 100)),
    ("high-NA EUV", Q(27, 2), Q(11, 20)),
)
FACTORS = ((Q(1, 4), Q(1, 2)), (Q(3, 10), Q(3, 5)), (Q(1, 2), Q(1)))
GLASS, WATER, RESIST = Q(39, 25), Q(36, 25), Q(17, 10)
HYPER = Q(27, 20)
TOPICS = (
    ("Quadratic loss of depth of focus", "theorem"),
    ("Shifted mask orders and intensity differences", "theorem"),
    ("No dense modulation below quarter-wave half-pitch", "theorem"),
    ("Tangential refraction invariant", "theorem"),
    ("Immersion alone cannot transmit into a low-index resist", "counterexample"),
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rational(value):
    q = Q(value)
    require(str(q) == value, "non-canonical rational")
    return q


def rayleigh():
    rows = []
    for name, wave, aperture in SYSTEMS:
        for k1, k2 in FACTORS:
            resolution = k1 * wave / aperture
            depth = k2 * wave / aperture**2
            rows.append(dict(system=name, wavelength_nm=str(wave), na=str(aperture),
                             k1=str(k1), k2=str(k2), half_pitch_nm=str(resolution),
                             dof_nm=str(depth)))
    # Raise the two dimensionless Rayleigh relations (=1) to these powers.
    return dict(identity_powers=[-2, 1], settings=rows)


def support():
    # Coefficients of the non-negative forms in the order given in check_support.
    return {
        "mask": [[0, 1, 1, 0, 0, 0, 0], [1, 0, 0, 1, 0, 0, 0]],
        "intensity": [[0, 0, 1, 0, 0, 1, 0], [0, 0, 0, 1, 1, 0, 0]],
        "full_pupil": [[0, 1, 1, 0, 0, 0, 1], [1, 0, 0, 1, 0, 0, 1]],
    }


def cases():
    for name, wave, aperture in SYSTEMS:
        b = aperture / wave
        for sigma in (Q(0), Q(1, 2), Q(1)):
            contact = 1 / ((1 + sigma) * b)
            for pitch in (Q(1023, 2048) / b, 1 / (2*b), contact, 5*contact/4):
                yield name, b, sigma, pitch


def cutoff():
    rows = []
    for name, b, sigma, pitch in dict.fromkeys(cases()):
        g = 1 / pitch
        # Fraction of a uniform line source carrying the +1 order.
        if sigma:
            admitted = max(0, min(2*sigma*b, (1+sigma)*b - g)) / (2*sigma*b)
        else:
            admitted = int(g <= b)
        mtf = max(0, 1 - g / (2*b))
        rows.append(dict(system=name, sigma=str(sigma), pitch_nm=str(pitch),
                         k1=str(pitch*b/2), positive_order=str(admitted),
                         rectangular_mtf=str(mtf), forbidden=int(g > 2*b)))
    # For a P-periodic grating in the forbidden region every non-zero
    # intensity harmonic is excluded. Scale an arbitrary positive DC to one.
    # Each polynomial is in ascending powers of the exposure dose.
    return dict(minimum_k1="1/4", samples=rows, forbidden_image={
        "intensity_support": [0], "maximum": [0, 1], "minimum": [0, 1],
        "contrast_numerator": [0, 0], "contrast_denominator": [0, 2],
    })


def trace(na, indices):
    layers = []
    for n in indices:
        sine = na / n
        normal_sq = n*n - na*na
        status = "forward" if sine < 1 else "grazing" if sine == 1 else "evanescent"
        layers.append(dict(index=str(n), required_sine=str(sine),
                           normal_squared=str(normal_sq), status=status))
        if sine >= 1:
            break
    return dict(na=str(na), layers=layers)


def generate():
    passing = [trace(HYPER, (GLASS, WATER, RESIST)),
               trace(Q(93, 100), (GLASS, Q(1), RESIST)),
               trace(Q(1), (GLASS, Q(1), RESIST)),
               trace(HYPER, (GLASS, HYPER, RESIST)),
               trace(HYPER, (GLASS, WATER, HYPER))]
    blocked = [trace(HYPER, (GLASS, WATER, Q(13, 10))),
               trace(HYPER, (GLASS, Q(1), RESIST))]
    return [dict(name=name, kind=kind, data=data)
            for (name, kind), data in zip(TOPICS, (rayleigh(), support(), cutoff(),
                                                    {"rays": passing}, {"rays": blocked}),
                                          strict=True)]


def check_rayleigh(data):
    # Formal exponents in R, D, A, wavelength, k1, k2. All bases are positive.
    r = (1, 0, 1, -1, -1, 0)
    d = (0, 1, 2, -1, 0, -1)
    i, j = data["identity_powers"]
    result = tuple(i*x + j*y for x, y in zip(r, d))
    require(result == (-2, 1, 0, 1, 2, -1), "resolution elimination")
    expected = [(name, w, a, x, y) for name, w, a in SYSTEMS for x, y in FACTORS]
    previous = {}
    for row, inputs in zip(data["settings"], expected, strict=True):
        w, a, x, y, width, focus = (rational(row[key]) for key in
                                    ("wavelength_nm", "na", "k1", "k2",
                                     "half_pitch_nm", "dof_nm"))
        require((row["system"], w, a, x, y) == inputs, "optical inputs")
        require(width*a == w*x and focus*a*a == w*y, "Rayleigh equations")
        require(focus*w*x*x == y*width*width, "quadratic focus identity")
        key = w, x, y
        if key in previous:
            old_r, old_d = previous[key]
            require(width < old_r and focus < old_d and
                    focus*old_r**2 == old_d*width**2, "aperture sweep")
        previous[key] = width, focus


def check_support(data):
    # Along an arbitrary unit direction the variables are b, c=sigma*b, s, u, v.
    # Source projection s and pupil projections u,v obey these seven inequalities.
    forms = ((0, 1, 1, 0, 0), (0, 1, -1, 0, 0),   # c ± s
             (1, 0, 0, 1, 0), (1, 0, 0, -1, 0),   # b ± u
             (1, 0, 0, 0, 1), (1, 0, 0, 0, -1),   # b ± v
             (1, -1, 0, 0, 0))                     # b - c
    for name, bound, freq in (("mask", (1, 1), (-1, 1, 0)),
                              ("intensity", (2, 0), (0, 1, -1)),
                              ("full_pupil", (2, 0), (-1, 1, 0))):
        for sign, weights in zip((1, -1), data[name], strict=True):
            require(len(weights) == len(forms) and
                    all(type(t) is int and t >= 0 for t in weights), "inequality sign")
            combined = tuple(sum(t*f for t, f in zip(weights, column)) for column in zip(*forms))
            require(combined == bound + tuple(sign*x for x in freq), "pupil bound")


def check_cutoff(data):
    limit = rational(data["minimum_k1"])
    require(4*limit == 1, "half-pitch normalisation")
    tested = set()
    for row in data["samples"]:
        sigma, pitch, k1, order, mtf = (rational(row[k]) for k in
                                         ("sigma", "pitch_nm", "k1", "positive_order",
                                          "rectangular_mtf"))
        matching = [(w, a) for name, w, a in SYSTEMS if name == row["system"]]
        require(len(matching) == 1 and pitch > 0 and 0 <= sigma <= 1, "cutoff inputs")
        (w, a), = matching
        b = a/w
        key = (row["system"], b, sigma, pitch)
        require(key not in tested, "duplicate support case")
        tested.add(key)
        require(2*k1*w == a*pitch, "pitch conversion")
        # Work in units of the pupil radius. Intersect the intervals directly.
        step = w/(a*pitch)
        low, high = max(-sigma, -1-step), min(sigma, 1-step)
        if sigma == 0:
            require(order == int(low <= high), "point source")
        else:
            require(2*sigma*order == max(0, high-low), "extended source")
        overlap = min(1, step+1) - max(-1, step-1)
        require(2*mtf == max(0, overlap), "pupil overlap")
        forbidden = k1 < limit
        require(row["forbidden"] == int(forbidden) and forbidden == (step > 2),
                "strict support boundary")
        if forbidden:
            require(low > high and order == mtf == 0, "forbidden order or beat")
    require(tested == set(cases()), "missing support case")
    image = data["forbidden_image"]
    # The maximum admissible absolute harmonic is floor(2*b*P).
    for _, b, _, pitch in tested:
        if pitch*b/2 < limit:
            highest = (2*b*pitch) // 1
            require(image["intensity_support"] == list(range(-highest, highest+1)) == [0],
                    "non-constant forbidden image")
    hi, lo = image["maximum"], image["minimum"]
    require(hi == lo == [0, 1], "dose dependence of the DC image")
    require(image["contrast_numerator"] == [a-b for a, b in zip(hi, lo)] == [0, 0]
            and image["contrast_denominator"] == [a+b for a, b in zip(hi, lo)]
            and image["contrast_denominator"][1] > 0, "contrast polynomial")


def check_ray(ray, na, indices, terminal):
    require(rational(ray["na"]) == na and len(ray["layers"]) == len(indices),
            "ray geometry")
    invariant = na
    for j, (layer, n) in enumerate(zip(ray["layers"], indices)):
        sine = rational(layer["required_sine"])
        normal_sq = rational(layer["normal_squared"])
        require(n == rational(layer["index"]) and n*sine == invariant, "Snell invariant")
        require(n*n*(1-sine*sine) == normal_sq, "normal component")
        invariant = n*sine
        expected = terminal if j+1 == len(indices) else "forward"
        sign = (normal_sq > 0) - (normal_sq < 0)
        require(layer["status"] == expected and
                sign == {"forward": 1, "grazing": 0, "evanescent": -1}[expected],
                "propagation classification")


def verify(records):
    require([(r["name"], r["kind"]) for r in records] == list(TOPICS), "optical coverage")
    scaling, bounds, pitches, transmitted, blocked = (r["data"] for r in records)
    check_rayleigh(scaling)
    check_support(bounds)
    check_cutoff(pitches)
    wet, dry, air_edge, fluid_edge, resist_edge = transmitted["rays"]
    check_ray(wet, HYPER, (GLASS, WATER, RESIST), "forward")
    check_ray(dry, Q(93, 100), (GLASS, Q(1), RESIST), "forward")
    check_ray(air_edge, Q(1), (GLASS, Q(1)), "grazing")
    check_ray(fluid_edge, HYPER, (GLASS, HYPER), "grazing")
    check_ray(resist_edge, HYPER, (GLASS, WATER, HYPER), "grazing")
    poor_resist, air_gap = blocked["rays"]
    check_ray(poor_resist, HYPER, (GLASS, WATER, Q(13, 10)), "evanescent")
    check_ray(air_gap, HYPER, (GLASS, Q(1)), "evanescent")
