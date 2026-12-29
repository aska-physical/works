"""Exact corrosion calculations. Quantities must be integers or Fractions."""

from fractions import Fraction as Q


# Charge per mole of electrons from the two SI defining constants.
FARADAY = Q(1602176634, 10**28) * (602214076 * 10**15)


def _exact(*values):
    if any(type(x) not in (int, Q) for x in values):
        raise TypeError("expected an integer or Fraction")
    return tuple(map(Q, values))


def _positive(*values):
    numbers = _exact(*values)
    if min(numbers) <= 0:
        raise ValueError("expected strictly positive quantities")
    return numbers


def tafel(i0_a, i0_c, factor_a, factor_c):
    """Partial current density magnitudes in A/m² for supplied Tafel factors."""
    a, c, x, y = _positive(i0_a, i0_c, factor_a, factor_c)
    return a * x, c / y


def decade(potential, equilibrium, beta):
    """Return an exact factor on a grid of whole decades."""
    e, e0 = _exact(potential, equilibrium)
    slope, = _positive(beta)
    exponent = (e - e0) / slope
    if exponent.denominator != 1:
        raise ValueError("supply a rational factor directly for off-grid data")
    return Q(10)**int(exponent)


def faraday(current, area, molar_mass, electrons, density):
    """Return mass loss (kg/s) and penetration (m/s) at unit current efficiency."""
    if type(electrons) is not int:
        raise TypeError("charge number must be an integer")
    amps, surface, molar, n, rho = _positive(current, area, molar_mass,
                                             electrons, density)
    loss = amps * molar / (n * FARADAY)
    return loss, loss / (rho * surface)


def limiting(limit, area_c, area_a):
    """Cathodic diffusion plateau, returning total A and anodic A/m²."""
    flux, cathode, anode = _positive(limit, area_c, area_a)
    amps = flux * cathode
    return amps, amps / anode


def window(e_pp, e_corr, e_pit, e_trans=None):
    """Screen for the first breakdown threshold on a common potential scale."""
    pp, e, pit = _exact(e_pp, e_corr, e_pit)
    if e_trans is not None:
        trans, = _exact(e_trans)
        if trans < pit and e >= trans:
            return "transpassive"
    if e >= pit:
        return "pitting"
    return "passive" if e > pp else "at or below passivation"


def protection(current, hours, capacity, utilisation, mass):
    """Return required kg and service hours at constant current in A and Ah/kg."""
    amps, time, effective, u, kg = _positive(current, hours, capacity, utilisation, mass)
    if u > 1:
        raise ValueError("utilisation cannot exceed one")
    usable = effective * u
    return amps * time / usable, kg * usable / amps


def hydrogen(e_protected, e_h2):
    """Increasing cathodic polarisation makes the signed potential more negative."""
    e, threshold = _exact(e_protected, e_h2)
    if e < threshold:
        return "overprotection"
    return "at threshold" if e == threshold else "above threshold"
