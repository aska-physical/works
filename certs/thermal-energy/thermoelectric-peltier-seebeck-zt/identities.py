"""Check denominator-cleared polynomial identities, coefficient by coefficient.

A monomial is a sorted tuple of indeterminate names. Integer coefficients
suffice after clearing the positive denominators described in the proofs.
"""

from collections import defaultdict


class Polynomial(dict):
    @staticmethod
    def terms(value):
        if type(value) is int:
            return {(): value}
        return value

    def __add__(self, other):
        out = Polynomial(self)
        for term, coefficient in self.terms(other).items():
            out[term] = out.get(term, 0) + coefficient
            if not out[term]:
                del out[term]
        return out

    __radd__ = __add__

    def __sub__(self, other):
        return self + other * (-1)

    def __rsub__(self, other):
        return self * (-1) + other

    def __mul__(self, other):
        out = defaultdict(int)
        for a, u in self.items():
            for b, v in self.terms(other).items():
                out[tuple(sorted(a+b))] += u*v
        return Polynomial((term, c) for term, c in out.items() if c)

    __rmul__ = __mul__


def symbols(names):
    return (Polynomial({(name,): 1}) for name in names.split())


def sq(x):
    return x*x


def theorems():
    s, r, k, t, d, i = symbols("S R K Tc span I")
    h = t+d
    cold = 2*s*t*i - r*sq(i) - 2*k*d
    hot = 2*s*h*i + r*sq(i) - 2*k*d
    disc = sq(s*t) - 2*r*k*d
    yield "cooler energy balance", [hot - cold - 2*i*(s*d+r*i)]
    yield "peak cooling and limiting span", [r*cold - disc + sq(r*i-s*t)]

    # e = R I - S Tc, j = R times a strictly positive current increment.
    # At a real upper root e >= 0 and e^2 = disc.
    e, j = symbols("excess increment")
    yield "overdrive and heating beyond the upper zero", [
        (disc-sq(e)) - (disc-sq(e+j)) - j*(2*e+j),
    ]

    # x = RI/S, Z(Tc+Th) = 2(m^2-1). Multiply the COP gap by
    # (m-1) 2 d (m+1) x (d+x), strictly positive for I > 0.
    x, m = symbols("x m")
    yield "optimum cooler COP", [
        (m*t-h)*(m*t+h) - (sq(m)-1)*sq(t) + d*(t+h),
        (m-1)*(2*(m*t-h)*x*(d+x) + d*(m+1)*x*(x-2*t))
        + sq(d)*(t+h) - (t+h)*sq((m-1)*x-d),
    ]

    absorbed = 2*s*h*i - r*sq(i) + 2*k*d
    rejected = 2*s*t*i + r*sq(i) + 2*k*d
    yield "generator energy balance", [absorbed - rejected - 2*i*(s*d-r*i)]

    load, z = symbols("load Z")
    yield "matched electrical power", [sq(1+load) - 4*load - sq(load-1)]

    # Divide hot-side heat by K d and multiply by (1+load)^2.
    # Replace 1 + Z(Tc+Th)/2 by m^2 in the resulting denominator.
    den = sq(load) + (2+z*h)*load + sq(m)
    u = 2*(sq(m)-1)
    yield "optimum generator efficiency", [
        2*sq(1+load) + z*(2*h*(1+load)-d) - 2*den - (2+z*(t+h)-2*sq(m)),
        den - load*(2*m+2+z*h) - sq(load-m),
        u*(m*h+t) - (m-1)*((2*m+2)*(t+h) + u*h),
    ]
    yield "strict Carnot ceiling", [d*(m*h+t) - d*h*(m-1) - d*(h+t)]

    # a^2 = kp rp, b^2 = kn rn. p and n are the leg conductances.
    a, b, p, n = symbols("a b p n")
    yield "unique optimum leg ratio", [
        (p+n)*(sq(a)*n+sq(b)*p) - p*n*sq(a+b) - sq(a*n-b*p),
    ]

    lorenz, sigma, lattice = symbols("L0 sigma lattice")
    electronic = lorenz*sigma*t
    yield "Wiedemann-Franz ceiling", [
        sq(s)*(electronic+lattice) - lorenz*sq(s)*sigma*t - sq(s)*lattice,
    ]


def check_identities():
    names = set()
    count = 0
    for name, residuals in theorems():
        if name in names or not residuals:
            raise ValueError(f"invalid theorem group {name}")
        names.add(name)
        for residual in residuals:
            if residual:
                raise ValueError(f"{name} has nonzero coefficients {residual}")
            count += 1
    if (len(names), count) != (10, 13):
        raise ValueError("incomplete identity suite")
    return len(names), count


if __name__ == "__main__":
    print("%d theorems, %d polynomial identities" % check_identities())
