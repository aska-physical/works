"""Universal cycle laws by exact polynomial expansion and sign certificates.

Throughout, t = tau_c > 1, h = theta > 1, c = eta_c and d = eta_t.
Write A = c d h. The reciprocals C = 1/c, D = 1/d and E = 1/e
(effectiveness e) are one plus non-negative losses x, y and z. This
change of variables covers every admissible choice and clears divisions.
Temperatures are relative to T1, specific energies relative to cp T1.
"""


class Polynomial(dict):
    """Integer coefficients indexed by sorted strings of one-letter factors."""

    @staticmethod
    def terms(value):
        if type(value) is int:
            return {"": value} if value else {}
        if isinstance(value, Polynomial):
            return value
        raise TypeError("expected a polynomial or an integer")

    def accumulate(self, key, amount):
        self[key] = self.get(key, 0) + amount
        if self[key] == 0:
            del self[key]

    def __add__(self, other):
        result = Polynomial(self)
        for key, coeff in self.terms(other).items():
            result.accumulate(key, coeff)
        return result

    __radd__ = __add__

    def __mul__(self, other):
        result = Polynomial()
        for m, a in self.items():
            for n, b in self.terms(other).items():
                result.accumulate("".join(sorted(m + n)), a * b)
        return result

    __rmul__ = __mul__

    def __neg__(self):
        return self * -1

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def at(self, **values):
        """Substitute all arguments simultaneously, including integer zeros."""
        result = Polynomial()
        for monomial, coeff in self.items():
            term = Polynomial({"": coeff})
            for factor in monomial:
                term *= values.get(factor, symbol(factor))
            result += term
        return result


def symbol(letter):
    return Polynomial({letter: 1})


def positive(poly, strict="uAv"):
    """All variables are non-negative. Only those in strict must be positive."""
    return (all(c > 0 for c in poly.values())
            and any(set(m) <= set(strict) for m in poly))


def prove():
    """Return the theorem catalogue only after checking every certificate."""
    results = {}

    def theorem(name, statement, *checks):
        if name in results or not checks or not all(checks):
            raise ValueError(f"failed polynomial certificate for {name}")
        results[name] = statement

    u, v, x, y, z, A = map(symbol, "uvxyzA")
    t, C, D, E = 1 + u, 1 + x, 1 + y, 1 + z
    h = A*C*D
    T2 = 1 + C*u
    # Multiply all specific energies and the exhaust temperature by t > 0.
    tT4 = t*h - A*C*u
    turbine = t*h - tT4
    compressor = t*(T2 - 1)
    W = turbine - compressor
    Q = t*(h - T2)

    theorem("Shaft balance",
            "w = d h (1 - 1/t) - (t - 1)/c = (t - 1)(A - t)/(c t).",
            D*turbine == h*(t - 1),
            compressor == C*t*(t - 1),
            W == C*u*(A - t))

    # v is the strictly positive distance to the boundary on either side.
    theorem("Work ceiling",
            "Work has the sign of A - t. For A <= 1 every t > 1 consumes work.",
            positive(W.at(A=t+v)),
            not W.at(A=t),
            positive(-W.at(A=t-v)),
            positive(-W.at(A=1-z)))

    theorem("Positive heat input",
            "If t < A then q = h - T2 exceeds w > 0.",
            Q - W == A - t + A*(x + t*C*y),
            positive((Q - W).at(A=t+v)))

    # At c = d = 1, A = h. Cancellation of h - t requires t < h here.
    ideal = dict(x=0, y=0)
    Qi, Wi = Q.at(**ideal), W.at(**ideal)
    theorem("Ideal efficiency and collapse",
            "For 1 < t < h, eta = 1 - 1/t < 1 - 1/h. At t = h, w = q = 0.",
            Qi == t*(A - t), Wi == u*(A - t),
            positive(Qi.at(A=t+v)),
            t*Wi == (t - 1)*Qi,
            (A - 1)*t - A*(t - 1) == A - t,
            positive((A - t).at(A=t+v)),
            not Wi.at(A=t), not Qi.at(A=t))

    # Either positive loss suffices for strictness, even if the other vanishes.
    loss = u*Q - t*W
    theorem("Irreversible efficiency loss",
            "For t < A and c d < 1, w/q < 1 - 1/t.",
            loss == u*t*(x + A*C*y),
            positive(loss, "uAx"), positive(loss, "uAy"))

    # For A = r^2, v = r - 1 > 0. A square vanishes only at t = r.
    r = 1 + v
    peak = C*v*v
    theorem("Unique work maximum",
            "If A = r^2 > 1 with r > 1, w(r) - w(t) = (t - r)^2/(c t). "
            "Thus w(r) = (r - 1)^2/c, with r = sqrt(h) in the ideal case.",
            W.at(A=r*r, u=v) == r*peak,
            t*peak - W.at(A=r*r) == C*(t - r)*(t - r),
            positive(peak), positive(C), positive(t))

    theorem("Lower optimum with losses",
            "If c d < 1 and A > 1, then 1 < sqrt(A) < sqrt(h).",
            h - A == A*(x + y + x*y),
            positive(h - A, "Ax"), positive(h - A, "Ay"))

    # The exchanger is active in both directions. Regenerated heat is R/(t E).
    gap = tT4 - t*T2
    R = E*Q - gap
    theorem("Regenerator direction",
            "For w > 0 and 0 < e <= 1, eta_reg - eta has the sign of T4 - T2.",
            R == z*Q + turbine,
            positive((R - E*W).at(A=t+v)),
            E*W*Q - W*R == W*gap,
            positive(W.at(A=t+v)))

    ideal_gap = gap.at(**ideal)
    theorem("Ideal crossover",
            "For 1 < t < h, regeneration helps below sqrt(h), is neutral at "
            "sqrt(h) and hurts above sqrt(h).",
            ideal_gap == A - t*t,
            positive(ideal_gap.at(A=t*t+v)),
            not ideal_gap.at(A=t*t),
            positive(-ideal_gap.at(A=t*t-v)))

    theorem("Brayton back work",
            "Compressor work divided by turbine work is t/A.",
            positive(turbine), A*compressor == t*turbine)

    # With constant liquid volume, the ideal pump work is the pressure
    # integral of v_f. Write 1/eta_p = 1 + z and use a positive pressure rise.
    volume, high, low, rise, steam = map(symbol, "fHLps")
    pump = (1 + z)*(volume*high - volume*low)
    actual = pump.at(H=low+rise)
    theorem("Rankine back work",
            "For constant v_f, pump work divided by positive steam turbine "
            "work is v_f DeltaP/(eta_p w_turb).",
            actual == volume*rise*(1 + z),
            positive(actual, "fp"), positive(steam, "s"))

    # Express both ratios in units of 1/2000. x and y are non-negative
    # distances from the relevant endpoints, independent of the cycle losses.
    theorem("Conditional back-work separation",
            "For Brayton B in [7/20, 13/20] and Rankine P in [13/1000, 7/400], "
            "20 <= B/P <= 50. Both endpoints can be attained.",
            (700 + x) - 20*(35 - y) == x + 20*y,
            50*(26 + y) - (1300 - x) == x + 50*y,
            700 == 20*35, 1300 == 50*26, 0 < 26 < 35 < 40)
    return results
