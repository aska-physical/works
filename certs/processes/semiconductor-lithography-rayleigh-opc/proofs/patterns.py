"""Coherent phase masks, spacing-only LELE and one-dimensional SADP.

All dimensions are at wafer scale in nm. See docs/patterns.md for the
normalisation of the optical fields and the scope of the geometric rules.
"""

from collections import deque
from fractions import Fraction
from itertools import combinations, product

_CLAIMS = (
    ("Alternating phase restores coherent contrast", "theorem"),
    ("Two-mask spacing and bipartite graphs", "theorem"),
    ("Uniform spacer pitch after mandrel removal", "theorem"),
    ("Three-feature T-junction conflict", "counterexample"),
    ("Five-feature T-junction conflict", "counterexample"),
)


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _phase_mask():
    pitch, wavelength, na = 80, 193, Fraction(27, 20)
    orders = range(-2, 3)
    frequencies = [Fraction(k, 2 * pitch) for k in orders]
    pupil = [int(abs(f) <= na / wavelength) for f in frequencies]
    data = {
        "pitch": pitch, "slot_width": pitch // 2,
        "wavelength": wavelength, "na": str(na),
        "orders": list(orders), "frequencies": list(map(str, frequencies)),
        "pupil": pupil,
    }
    for name, phase in (("binary", 1), ("alternating", -1)):
        # Translation through half the cell contributes (-1)^k.
        pair = [1 + phase * (-1 if k % 2 else 1) for k in orders]
        field = [a * b for a, b in zip(pair, pupil)]
        # One surviving absolute order per mask. Its positive single-slot
        # envelope divides out. Real coefficients give a real autocorrelation.
        power = [sum(a * b for a, b in zip(field, field[d:])) for d in orders if d >= 0]
        modulation = 2 * power[2]
        data[name] = {
            "slot_signs": [1, phase], "pair_factors": pair, "field": field,
            "intensity_coefficients": power,
            "extrema": [power[0] - modulation, power[0] + modulation],
            "contrast": str(Fraction(modulation, power[0])),
        }
    return data


def _check_phase(data):
    # Cross-multiply against the aperture to bound ALL omitted orders.
    period = 2 * data["pitch"]
    _require((period, data["slot_width"], data["wavelength"], data["na"])
             == (160, 40, 193, "27/20"), "wrong optical geometry")
    _require(193 * 20 < period * 27 < 2 * 193 * 20, "wrong pupil band")
    _require(0 < 2 * data["slot_width"] < period, "slot envelope zero")
    orders = [-2, -1, 0, 1, 2]
    expected = {
        "pitch": 80, "slot_width": 40, "wavelength": 193, "na": "27/20",
        "orders": orders, "frequencies": [str(Fraction(k, period)) for k in orders],
        "pupil": [0, 1, 1, 1, 0],
    }
    for name, second in (("binary", 1), ("alternating", -1)):
        # Evaluate the field at the slot centre and halfway to the next
        # slot. Equal sidebands cancel at the latter point. The intensities
        # there determine the constant and second harmonic independently.
        dc, side = 1 + second, 1 - second
        _require(dc * side == 0, "mixed orders invalidate normalisation")
        high, low = (dc + 2 * side) ** 2, dc ** 2
        expected[name] = {
            "slot_signs": [1, second], "pair_factors": [dc, side, dc, side, dc],
            "field": [0, side, dc, side, 0],
            "intensity_coefficients": [(high + low) // 2, 0, (high - low) // 4],
            "extrema": [low, high],
            "contrast": str(Fraction(high - low, high + low)),
        }
    _require(data == expected, "phase-mask spectrum or contrast mismatch")


def colour_or_cycle(size, edges):
    """Return a proper two-colouring or the vertices of a simple odd cycle."""
    neighbours = [[] for _ in range(size)]
    for a, b in edges:
        neighbours[a].append(b)
        neighbours[b].append(a)
    colours = [-1] * size
    parent = [-1] * size
    for root in range(size):
        if colours[root] != -1:
            continue
        colours[root] = 0
        queue = deque([root])
        while queue:
            a = queue.popleft()
            for b in neighbours[a]:
                if colours[b] == -1:
                    parent[b] = a
                    colours[b] = 1 - colours[a]
                    queue.append(b)
                elif colours[b] == colours[a]:
                    # Adjacent BFS levels differ by at most one. Equal
                    # parity therefore means equal depth in this tree.
                    left, right = [a], [b]
                    while parent[left[-1]] != parent[right[-1]]:
                        left.append(parent[left[-1]])
                        right.append(parent[right[-1]])
                    return {"odd_cycle": left + [parent[left[-1]]] + right[::-1]}
    return {"colours": colours}


def _layout(rectangles, spacing):
    edges = []
    for i, j in combinations(range(len(rectangles)), 2):
        a, b = rectangles[i], rectangles[j]
        dx = max(0, a[0] - b[2], b[0] - a[2])
        dy = max(0, a[1] - b[3], b[1] - a[3])
        if dx * dx + dy * dy < spacing * spacing:
            edges.append([i, j])
    return {
        "rectangles": rectangles, "spacing": spacing, "edges": edges,
        "witness": colour_or_cycle(len(rectangles), edges),
    }


def _grating():
    return [[80 * i, 0, 80 * i + 40, 500] for i in range(8)]


def _junction(n):
    stem = [-18, -70, 18, 0]
    if n == 3:
        return [stem, [-82, 19, -9, 31], [9, 19, 82, 31]]
    return [stem, [-28, 18, -11, 26], [-82, 36, -9, 48],
            [9, 36, 82, 48], [11, 18, 28, 26]]


def _obstruction(n):
    rectangles = _junction(n)
    x, y, u, v = rectangles[0]
    split = [[x, y, 1, v], [-1, y, u, v]] + rectangles[1:]
    return {"whole": _layout(rectangles, 20), "stitched": _layout(split, 20)}


def _check_witness(n, edges, witness):
    if "colours" in witness:
        colours = witness["colours"]
        _require(set(witness) == {"colours"} and len(colours) == n
                 and set(colours) <= {0, 1}
                 and all(colours[a] != colours[b] for a, b in edges),
                 "invalid colour assignment")
        return True
    cycle = witness["odd_cycle"]
    _require(set(witness) == {"odd_cycle"} and 3 <= len(cycle) <= n
             and len(set(cycle)) == len(cycle) and len(cycle) % 2 == 1
             and all((min(a, b), max(a, b)) in edges
                     for a, b in zip(cycle, cycle[1:] + cycle[:1])),
             "invalid odd cycle")
    return False


def _check_layout(layout, rectangles, spacing, possible):
    _require(set(layout) == {"rectangles", "spacing", "edges", "witness"}
             and layout["rectangles"] == rectangles and layout["spacing"] == spacing,
             "layout input changed")
    n = len(rectangles)
    edges = []
    for i, j in combinations(range(n), 2):
        a, b = rectangles[i], rectangles[j]
        # Negative signed overlap is a gap on that axis.
        overlap = [min(a[k + 2], b[k + 2]) - max(a[k], b[k]) for k in (0, 1)]
        if sum(min(0, v) ** 2 for v in overlap) < spacing ** 2:
            edges.append((i, j))
    _require(layout["edges"] == [list(e) for e in edges], "incorrect conflict graph")
    _require(_check_witness(n, edges, layout["witness"]) == possible,
             "unexpected decomposition result")
    # Exhaust the complete assignment space independently of graph search.
    count = sum(all(c[a] != c[b] for a, b in edges)
                for c in product((0, 1), repeat=n))
    _require(count == (2 if possible else 0), "unexpected number of legal splits")


def _check_obstruction(data, n):
    _require(set(data) == {"whole", "stitched"}, "incomplete stitch trial")
    rectangles = _junction(n)
    _check_layout(data["whole"], rectangles, 20, False)
    _require(len(data["whole"]["edges"]) ==
             len(data["whole"]["witness"]["odd_cycle"]) == n,
             "expected a chordless cycle")
    split = data["stitched"]["rectangles"]
    # The overlapping strips must reconstruct the whole stem exactly.
    a, b = split[:2]
    stem = rectangles[0]
    _require(len(a) == len(b) == 4 and split[2:] == rectangles[1:]
             and a[1::2] == b[1::2] == stem[1::2]
             and stem[0] == a[0] < b[0] < a[2] < b[2] == stem[2]
             and a[2] - b[0] == 2 and a[2] + b[0] == 0,
             "stitch changed the design")
    _check_layout(data["stitched"], split, 20, True)


def _census(check=False):
    """Cross-check the constructive search on all simple graphs up to order five."""
    totals = []
    for n in range(1, 6):
        pairs = list(combinations(range(n), 2))
        good = 0
        for flags in product((0, 1), repeat=len(pairs)):
            edges = [e for e, take in zip(pairs, flags) if take]
            answer = colour_or_cycle(n, edges)
            if check:
                possible = any(all(c[a] != c[b] for a, b in edges)
                               for c in product((0, 1), repeat=n))
                _require(_check_witness(n, edges, answer) == possible,
                         "graph search disagrees with exhaustive assignment")
            good += int("colours" in answer)
        totals.append({"vertices": n, "bipartite": good, "obstructed": 2 ** len(pairs) - good})
    return totals


def _spacers():
    pitch, width, thickness = 160, 40, 40
    mandrels = [[x, x + width] for x in range(thickness, 4 * pitch, pitch)]
    spacers = []
    for x, _ in mandrels:
        spacers.extend([[x - thickness, x], [x + width, x + width + thickness]])
    return {"pitch": pitch, "width": width, "thickness": thickness,
            "mandrels": mandrels, "spacers": spacers,
            "spacer_pitch": spacers[1][0] - spacers[0][0]}


def _check_split(lele, sadp):
    _require(set(lele) == {"grating", "census"} and lele["census"] == _census(check=True),
             "missing graph coverage")
    grating = _grating()
    _check_layout(lele["grating"], grating, 120, True)
    colours = lele["grating"]["witness"]["colours"]
    # Adjacent 40 nm spaces conflict. A 120 nm space is exactly legal.
    _require(all(colours[i] == (i % 2) ^ colours[0] for i in range(8)),
             "pitch was not doubled on each mask")
    _require(set(sadp) == {"pitch", "width", "thickness", "mandrels", "spacers", "spacer_pitch"}
             and (sadp["pitch"], sadp["width"], sadp["thickness"]) == (160, 40, 40),
             "changed mandrel dimensions")
    spacers = sadp["spacers"]
    _require(spacers == [[r[0], r[2]] for r in grating]
             and len(sadp["mandrels"]) == 4, "spacers miss target lines")
    for i, (left, right) in enumerate(sadp["mandrels"]):
        _require([left, right] == [spacers[2 * i][1], spacers[2 * i + 1][0]]
                 and left == 40 + i * sadp["pitch"] and right - left == sadp["width"],
                 "spacer not flush with mandrel")
    half = sadp["spacer_pitch"]
    _require(half == sadp["width"] + sadp["thickness"] == sadp["pitch"] - half
             and all(b[0] - a[0] == half for a, b in zip(spacers, spacers[1:])),
             "non-uniform spacer pitch")


def generate():
    rows = [_phase_mask(), {"grating": _layout(_grating(), 120), "census": _census()},
            _spacers(), _obstruction(3), _obstruction(5)]
    return [{"name": name, "kind": kind, "data": row}
            for (name, kind), row in zip(_CLAIMS, rows)]


def verify(records):
    try:
        _require(len(records) == len(_CLAIMS), "missing pattern claims")
        for record, (name, kind) in zip(records, _CLAIMS):
            _require(set(record) == {"name", "kind", "data"}
                     and (record["name"], record["kind"]) == (name, kind),
                     "pattern claim changed")
        phase, lele, sadp, three, five = [r["data"] for r in records]
        _check_phase(phase)
        _check_split(lele, sadp)
        _check_obstruction(three, 3)
        _check_obstruction(five, 5)
    except (KeyError, IndexError, TypeError, ZeroDivisionError) as error:
        raise ValueError("malformed pattern certificate") from error
