"""Exact photon, tandem and shaded-string balances. See docs/optics.md for units."""

from copy import deepcopy
from fractions import Fraction as F
from itertools import combinations
from re import fullmatch


THEOREMS = (
    "Spectral power partition and strict bound for distinct occupied energies",
    "Zero ultimate efficiency in both bandgap limits for finite spectra",
    "Attainment of the ultimate efficiency maximum at an occupied energy",
    "Maximum common current of two fixed-voltage subcells",
    "Stack-voltage mismatch and the gain from independent extraction",
    "Reverse dissipation above the shaded short-circuit current",
    "Bypass conduction threshold and power recovery at fixed current",
)
COUNTEREXAMPLES = (
    "A monochromatic spectrum can attain unit ultimate efficiency",
    "Stack voltage times current mismatch can exceed the four-terminal gain",
    "A shaded series cell can still supply positive power under a light load",
)

# Photon energy in eV, charge times photon flux in mA/cm².
BINS = (
    (F(3, 5), F(5)), (F(4, 5), F(15, 2)), (F(11, 10), F(12)),
    (F(7, 5), F(8)), (F(17, 10), F(8)), (F(2), F(6)),
    (F(5, 2), F(4)), (F(3), F(2)),
)
# Series current density in mA/cm², bypass forward drop in V.
LOADS = tuple((F(j), F(2, 5)) for j in (8, 10, 11, 12, 13, 30)) + (
    (F(30), F(4)), (F(30), F(5)),
)


def partition(bins, gap):
    """One electron–hole pair per absorbed photon, with no voltage losses."""
    transmitted = heat = useful = F(0)
    for energy, flux in bins:
        if energy < gap:
            transmitted += energy * flux
        else:
            heat += (energy - gap) * flux
            useful += gap * flux
    power = transmitted + heat + useful
    return dict(gap=gap, transmitted=transmitted, thermalised=heat,
                useful=useful, efficiency=useful / power)


def tandem(bins, bottom, top):
    """A top absorber filters the spectrum before the bottom absorber."""
    jt = sum(flux for energy, flux in bins if energy >= top)
    jb = sum(flux for energy, flux in bins if bottom <= energy < top)
    vt, vb = top - F(2, 5), bottom - F(2, 5)
    common = min(jt, jb)
    series = (vt + vb) * common
    independent = vt * jt + vb * jb
    return dict(top_gap=top, bottom_gap=bottom, top_voltage=vt, bottom_voltage=vb,
                top_current=jt, bottom_current=jb, common=common, series=series,
                independent=independent, mismatch=(vt + vb) * abs(jt - jb),
                gain=independent - series)


def shaded_string(count, lit_voltage, short_current, resistance, current, drop):
    """One constant-drop diode across the shaded cell, at a prescribed current."""
    lit = (count - 1) * lit_voltage
    volts_per_milliamp = F(resistance, 1000)
    bare = volts_per_milliamp * (short_current - current)
    threshold = short_current + drop / volts_per_milliamp
    cell = min(current, threshold)
    bypass = current - cell
    voltage = volts_per_milliamp * (short_current - cell)
    return dict(current=current, drop=drop, threshold=threshold,
                bare_voltage=bare, bare_heat=max(F(0), -bare * current),
                cell_current=cell, bypass_current=bypass, cell_voltage=voltage,
                cell_heat=max(F(0), -voltage * cell), diode_heat=drop * bypass,
                bare_power=current * (lit + bare), power=current * (lit + voltage),
                recovery=current * (voltage - bare))


def generate():
    energies = [e for e, _ in BINS]
    incident = sum(e * f for e, f in BINS)
    sweep = [partition(BINS, g) for g in [F(0), *energies, F(4)]]
    best = max(sweep, key=lambda row: row["efficiency"])
    string = dict(count=36, lit_voltage=F(1, 2), short_current=F(10), resistance=F(200))
    return dict(
        bins=[dict(energy=e, charge_flux=f) for e, f in BINS],
        incident=incident, origin_slope=sum(f for _, f in BINS) / incident,
        cutoff=max(energies), sweep=sweep,
        peak=dict(gap=best["gap"], efficiency=best["efficiency"]),
        monochromatic=partition([(F(2), F(6))], F(2)),
        tandems=[tandem(BINS, b, t) for b, t in combinations(energies, 2)],
        string=string, loads=[shaded_string(**string, current=j, drop=d) for j, d in LOADS],
    )


def _require(condition, description):
    if not condition:
        raise ValueError(description)


def _keys(row, names):
    _require(type(row) is dict and row.keys() == set(names.split()), f"expected {names}")


def _rows(rows, size):
    _require(type(rows) is list and len(rows) == size, f"expected {size} rows")
    return rows


def _values(row, names):
    _keys(row, names)
    for key in names.split():
        text = row[key]
        _require(type(text) is str and fullmatch(r"-?[0-9]+/[1-9][0-9]*", text), key)
        number = F(text)
        _require(text == f"{number.numerator}/{number.denominator}", key)
        yield number


def _verify_spectrum(data):
    bins = [tuple(_values(row, "energy charge_flux")) for row in _rows(data["bins"], 8)]
    _require(tuple(bins) == BINS, "spectral inputs")
    incident, slope, cutoff = _values(
        {k: data[k] for k in ("incident", "origin_slope", "cutoff")},
        "incident origin_slope cutoff",
    )
    _require(incident == sum(e * f for e, f in bins) == 75, "incident power")
    _require(incident * slope == sum(f for _, f in bins), "low-gap slope")
    _require(cutoff == bins[-1][0], "high-gap cutoff")

    # Remove each occupied bin after its right endpoint. This proves the
    # whole profile from the linear segments and gives a second current tally.
    tail, below, previous = incident * slope, F(0), F(0)
    currents = {}
    peak, efficiency = _values(data["peak"], "gap efficiency")
    fields = "gap transmitted thermalised useful efficiency"
    for row, (energy, flux) in zip(_rows(data["sweep"], 10), [(0, 0), *bins, (4, 0)]):
        gap, passed, heat, useful, eta = _values(row, fields)
        _require(gap == energy and gap >= previous, "sweep order")
        _require(passed == below and useful == gap * tail, "absorption edge")
        _require(heat >= 0 and passed + heat + useful == incident, "power split")
        _require(eta * incident == useful and 0 <= eta < 1, "efficiency")
        _require(eta == efficiency if gap == peak else eta < efficiency, "unique maximum")
        _require((tail > 0) == (gap <= cutoff), "remaining photon flux")
        currents[gap] = tail
        previous, tail, below = gap, tail - flux, below + energy * flux
    _require(tail == 0 and below == incident, "spectrum exhausted")
    _require((peak, efficiency) == (F(11, 10), F(44, 75)), "peak")
    mono = tuple(_values(data["monochromatic"], fields))
    _require(mono == (2, 0, 0, 2 * 6, 1), "single occupied bin at its bandgap")
    return currents


def _verify_tandems(rows, currents):
    cases = set()
    fields = ("top_gap bottom_gap top_voltage bottom_voltage top_current bottom_current "
              "common series independent mismatch gain")
    for row, ((b, _), (t, _)) in zip(_rows(rows, 28), combinations(BINS, 2)):
        gt, gb, vt, vb, jt, jb, j, p2, p4, mismatch, gain = _values(row, fields)
        _require((gt, gb) == (t, b) and gt - vt == gb - vb == F(2, 5), "subcell gaps")
        _require(jt == currents[t] and jt + jb == currents[b], "filtered currents")
        _require(0 <= j <= jt and j <= jb and j in (jt, jb), "binding current limit")
        _require(p2 == j * (vt + vb) and p4 == vt * jt + vb * jb, "terminal powers")
        _require(mismatch + p2 == (vt + vb) * max(jt, jb), "stack mismatch")
        extra = vt * (jt - jb) if jt > jb else vb * (jb - jt)
        _require(gain == extra == p4 - p2, "independent extraction")
        _require(0 < gain < mismatch if jt != jb else gain == mismatch == 0, "gain bounds")
        cases.add((jt > jb) - (jt < jb))
    _require(cases == {-1, 0, 1}, "both limiting subcells and exact matching")


def _verify_string(string, rows):
    _keys(string, "count lit_voltage short_current resistance")
    count = string["count"]
    _require(type(count) is int and count == 36, "string length")
    lit, sc, r = _values({k: v for k, v in string.items() if k != "count"},
                         "lit_voltage short_current resistance")
    _require((lit, sc, r) == (F(1, 2), 10, 200), "string parameters")
    fields = ("current drop threshold bare_voltage bare_heat cell_current bypass_current "
              "cell_voltage cell_heat diode_heat bare_power power recovery")
    for row, load in zip(_rows(rows, len(LOADS)), LOADS):
        j, d, limit, v0, h0, jc, jd, v, hc, hd, p0, p, gain = _values(row, fields)
        _require((j, d) == load and (limit - sc) * r == 1000 * d, "bypass threshold")
        _require(1000 * v0 == r * (sc - j) and 1000 * v == r * (sc - jc), "cell law")
        _require(jc + jd == j and jc >= 0 and jd >= 0, "bypass current split")
        _require(v >= -d and (v + d) * jd == 0, "ideal diode constraint")
        _require(h0 == (-j * v0 if j > sc else 0), "unprotected dissipation")
        _require(hc == (-jc * v if v < 0 else 0) and hd == d * jd, "heat split")
        source = (count - 1) * lit * j
        _require(p0 == source + v0 * j and p == source + v * jc - hd, "string powers")
        _require(gain == p - p0 == j * max(0, -v0 - d), "recovered power")
        _require((gain > 0) == (j > limit) == (jd > 0), "strict turn-on")


def verify(data):
    _keys(data, "bins incident origin_slope cutoff sweep peak monochromatic tandems string loads")
    currents = _verify_spectrum(data)
    _verify_tandems(data["tandems"], currents)
    _verify_string(data["string"], data["loads"])


def mutations(data):
    """Substitute a wrong physical quantity, including the turn-on boundary."""
    changes = (
        ("omit fractional bin flux", ("bins", 1, "charge_flux"), "7/1"),
        ("round low-gap slope", ("origin_slope",), "1/1"),
        ("premature high-gap cutoff", ("cutoff",), "5/2"),
        ("exclude photons at the gap", ("sweep", 3, "useful"), "154/5"),
        ("omit thermalisation", ("sweep", 3, "thermalised"), "0/1"),
        ("move peak to neighbouring bin", ("peak", "gap"), "7/5"),
        ("strict monochromatic bound", ("monochromatic", "efficiency"), "99/100"),
        ("double count photons in bottom cell", ("tandems", 0, "bottom_current"), "105/2"),
        ("use stronger cell current", ("tandems", 0, "common"), "95/2"),
        ("use stack mismatch as gain", ("tandems", 0, "gain"), data["tandems"][0]["mismatch"]),
        ("heat under light load", ("loads", 0, "bare_heat"), "16/5"),
        ("conduct at equality", ("loads", 3, "bypass_current"), "1/1"),
        ("ignore residual cell heat", ("loads", 5, "cell_heat"), "0/1"),
        ("neglect bypass drop", ("loads", 5, "recovery"), "120/1"),
    )
    for name, path, replacement in changes:
        edited = deepcopy(data)
        node = edited
        for key in path[:-1]:
            node = node[key]
        node[path[-1]] = replacement
        yield name, edited
