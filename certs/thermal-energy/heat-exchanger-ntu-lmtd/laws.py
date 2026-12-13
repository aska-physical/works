"""Cleared polynomial identities supporting the sign arguments in PROOFS.md."""


def check(identity):
    # Normalise by inlet span. Swap the streams to change the smaller rate.
    identity((1, 1), lambda e, r: (1-e) - r*e - (1-(1+r)*e),
             "hot stream has the smaller capacity rate")
    identity((1, 1), lambda e, r: (1-r*e) - e - (1-(1+r)*e),
             "cold stream has the smaller capacity rate")
    identity((1, 1), lambda n, m: m*(1+n) - n*(1+m) - (m-n),
             "balanced increase")
    identity((1,), lambda n: (1+n) - n - 1, "balanced deficit")
    identity((1, 1), lambda r, e: (1+r) - (1+r)*(1-e) - (1+r)*e,
             "parallel outlet gap")
    identity((1, 1), lambda r, x: (1+r)*(1-x) - (1-r*x) - (r-x),
             "counter-flow cross")
    identity((1, 1), lambda r, x: (1-r*x) - (1-x) - x*(1-r),
             "smaller counter-flow approach")
    identity((1, 1), lambda r, x: (1-r*x) - r*(1-x) - (1-r),
             "larger counter-flow approach")

    # Derivatives after clearing t(t+1)^2 or u^2, where t = u^2 > 1.
    identity((2,), lambda t: (1+t)**2 - 4*t - (t-1)**2,
             "logarithmic mean below arithmetic")
    identity((2,), lambda u: u*u + 1 - 2*u - (u-1)**2,
             "logarithmic mean above geometric")
    identity((10,), lambda v: (1-v)*sum(v**j for j in range(10)) - 1 + v**10,
             "geometric remainder in the log integral")

    # n = G/Cmin, a = G Rf. Subtract n/(1+n+a) from n/(1+n).
    identity((2, 1), lambda n, a: n*(1+n+a) - n*(1+n) - n*a,
             "balanced effectiveness loss")
    identity((1, 1), lambda g, f: (1+g*f) - g*f - 1, "added thermal resistance")
    identity((1, 1), lambda k, a: k - (1+k*a) - (k*(1-a)-1),
             "fixed total resistance area threshold")
    # At fixed specific resistance the ratio of installed dirty UA to the
    # target is k/(1+a). Subtract one and clear the denominator.
    identity((1, 1), lambda k, a: k - (1+a) - ((k-1)-a),
             "fixed area-specific resistance threshold")
    # Difference of counter-flow ratings at two exponential factors x < y.
    identity((1, 1, 1), lambda r, x, y:
             (1-x)*(1-r*y) - (1-y)*(1-r*x) - (y-x)*(1-r),
             "strict unbalanced fouling loss")

    # At fraction t of total duty the local gap interpolates the two ends.
    identity((1, 1, 1), lambda a, b, t: a + t*(b-a) - ((1-t)*a + t*b),
             "finite-area pinch")
    identity((1, 1, 1), lambda h, c, q: q*h - q*c - q*(h-c),
             "local entropy sign")
