"""Polynomial certificates after clearing strictly positive denominators.

A key such as 'aat' stands for a²t. A zero residual means every integer
coefficient vanished, with no grid or numerical tolerance involved.
"""


class Poly(dict):
    def __add__(self, other):
        terms = Poly(self)
        for key, value in other.items():
            terms[key] = terms.get(key, 0) + value
            if terms[key] == 0:
                del terms[key]
        return terms

    def __sub__(self, other):
        return self + (-1)*other

    def __mul__(self, other):
        if type(other) is int:
            other = Poly({"": other})
        terms = Poly()
        for k, x in self.items():
            for l, y in other.items():
                key = "".join(sorted(k + l))
                terms[key] = terms.get(key, 0) + x*y
        return Poly({k: x for k, x in terms.items() if x})

    __rmul__ = __mul__

    def diff(self, variable):
        return Poly({k.replace(variable, "", 1): v*k.count(variable)
                     for k, v in self.items() if variable in k})


def equal(left, right):
    if left != right:
        raise ValueError(f"nonzero polynomial residual {left - right}")


def positive(expression):
    # a, t, internal pressure p and the outward radius increment s are
    # strictly positive. Do not infer a strict sign from p_o >= 0.
    if not expression or any(v <= 0 or set(k) - set("atps")
                             for k, v in expression.items()):
        raise ValueError(f"strict positivity unproved for {expression}")


def vessel_proofs():
    a, t, r, p, q, nu, s = (Poly({k: 1}) for k in "atrpqns")
    b = a + t
    aa, bb, rr = a*a, b*b, r*r
    d = bb - aa
    equal(d, t*(b+a))
    positive(d)

    # All three stresses here have denominator d*r². The constants
    # mean and moment carry the common denominator d implicitly.
    mean, moment = p*aa - q*bb, (p-q)*aa*bb
    axial = mean*rr
    radial, hoop = axial - moment, axial + moment
    equal(mean*aa - moment, (-1)*p*d*aa)
    equal(mean*bb - moment, (-1)*q*d*bb)
    # r*d(sigma_r)/dr + sigma_r - sigma_theta = 0
    equal(r*radial.diff("r") - radial, hoop)
    yield "Lamé equilibrium and both boundary tractions"

    equal(radial + hoop, 2*axial)
    # Isotropic Hooke law. With a uniform end load the axial strain
    # has no radial gradient. Compatibility requires d(r*e_h)/dr = e_r.
    er = radial - nu*(hoop + axial)
    eh = hoop - nu*(radial + axial)
    ez = axial - nu*(radial + hoop)
    equal(ez, (mean - 2*nu*mean)*rr)
    equal(r*eh.diff("r") - eh, er)
    yield "Constant radial plus hoop stress and uniform axial strain"

    equal(hoop - axial, axial - radial)
    equal(hoop - radial, 2*moment)
    differences = (hoop - radial, hoop - axial, axial - radial)
    equal(sum((x*x for x in differences), Poly()), 6*moment*moment)
    yield "Closed-end Tresca and squared von Mises reductions"

    # At p_o = 0, compare r = a+s with the bore, for any s > 0.
    # The peak has numerator p*(b²+a²) over d.
    peak = p*(bb+aa)
    rs = (a+s)*(a+s)
    fall = peak*rs - (p*aa*rs + p*aa*bb)
    equal(fall, p*bb*s*(2*a+s))
    positive(fall)
    yield "Inner-wall hoop maximum under internal pressure alone"

    # The thin stress p*a/t has numerator p*a*(b+a) over d.
    thin, tresca = p*a*(b+a), 2*p*bb
    equal(peak - thin, p*b*t)
    equal(tresca - peak, p*d)
    positive(peak - thin)
    positive(tresca - thin)
    yield "Strict thin-wall underprediction of hoop and Tresca stresses"

    # The excesses have denominators d and d², respectively. Their
    # numerators have strictly lower degree in t than the denominators.
    excess = tresca - 2*p*d
    square_excess = 3*p*p*bb*bb - 3*p*p*d*d
    equal(excess, 2*p*aa)
    equal(square_excess, 3*p*p*aa*(2*bb - aa))
    for numerator, denominator in ((excess, d), (square_excess, d*d)):
        positive(numerator)
        positive(denominator)
        if max(k.count("t") for k in numerator) >= max(k.count("t") for k in denominator):
            raise ValueError("vanishing excess unproved")
    yield "Infinite-wall Tresca and von Mises pressure ceilings"
