"""Expand denominator-cleared identities over Z and reject a fault in each."""


class Poly:
    """Each monomial is a sorted tuple of variable names, with repeats."""

    def __init__(self, terms):
        self.terms = {m: c for m, c in terms.items() if c}

    def __add__(self, other):
        out = self.terms.copy()
        for m, c in coefficients(other).items():
            out[m] = out.get(m, 0) + c
        return Poly(out)

    def __mul__(self, other):
        out = {}
        for m, c in self.terms.items():
            for n, d in coefficients(other).items():
                key = tuple(sorted(m + n))
                out[key] = out.get(key, 0) + c * d
        return Poly(out)

    __radd__ = __add__
    __rmul__ = __mul__

    def __neg__(self):
        return self * -1

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other


def coefficients(x):
    return {(): x} if type(x) is int else x.terms


def symbols(names):
    return tuple(Poly({(name,): 1}) for name in names.split())


def square(x):
    return x * x


def product(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return a*e + b*g, a*f + b*h, c*e + d*g, c*f + d*h


def det(m):
    a, b, c, d = m
    return a*d - b*c


def propagation(d):
    return 1, d, 0, 1


def surface(i, j, r):
    return j*r, 0, i-j, i*r  # Scaled by j*r


def mirror(r):
    return r, 0, -2, r  # Scaled by r


def reflected(nx, ny):
    # Incoming (-1,0), outgoing direction scaled by the squared normal length.
    return nx*nx - ny*ny, 2*nx*ny


def identities():
    """Yield name, left side, right side, corrupted right side."""
    x, a, t = symbols("x a t")
    # Each leg is strictly above its tangent when a > 0 and t != 0.
    lengths = (x*x + a*a) * (square(x+t) + a*a)
    dot = x*(x+t) + a*a
    yield "Fermat support", lengths - square(dot), square(a*t), square(x*t)

    u, i, j = symbols("u n1 n2")
    s, c, w = 2*u, 1-u*u, 1+u*u  # sin = s/w, cos = c/w
    yield "unit direction", s*s + c*c, w*w, w
    q = square(j*w) - square(i*s)  # (j*w)^2 times transmitted cosine squared
    yield "critical angle", q, (j*w-i*s)*(j*w+i*s), square(j*w-i*s)

    # Each difference of squares tests equality of nonnegative magnitudes
    # in the propagating regime. At Brewster incidence j*c = i*s.
    brewster = (j*c-i*s)*(j*c+i*s)
    yield "orthogonality", c*c*q - square(i*s*s), w*w*brewster, w*brewster
    yield "Fresnel p", square(j*j*c) - i*i*q, (j*j-i*i)*brewster, (i*i-j*j)*brewster
    yield "Fresnel s", square(i*c) - q, (i*i-j*j)*w*w, (j*j-i*i)*w*w

    # Sphere hit R*(1-c/w, s/w), axial intercept R*(1-w/(2*c)).
    # Test collinearity with the reflected direction after clearing 2*c*w.
    r, y, f = symbols("R y f")
    vx, vy = reflected(-c, s)
    offset = 2*c*r*(w-c)*vy - 2*c*r*s*vx
    yield "sphere", offset, r*(2*c-w)*w*vy, r*c*w*vy  # Fault uses R/2
    vx, vy = reflected(-2*f, y)
    yield "parabola", -4*f*y*vx, (4*f*f-y*y)*vy, (8*f*f-y*y)*vy

    m = symbols("A B C D")
    n = symbols("E F G H")
    a, b, c, d = m
    y, p, z, t = symbols("y p z t")
    yield "determinant", det(product(m, n)), det(m)*det(n), det(m)+det(n)
    rays = (y, z, p, t)
    yield "wedge", det(product(m, rays)), det(m)*(y*t-z*p), det(m)*(y*t+z*p)
    # Squared half-widths of the image of a unit disk.
    widths = (a*a+b*b)*(c*c+d*d)
    yield "width bound", widths - square(det(m)), square(a*c+b*d), 0

    f, so, si = symbols("f so si")
    thin = product(propagation(si), product((f, 0, -1, f), propagation(so)))
    yield "imaging", thin[1], f*(so+si)-so*si, f*(so+si)+so*si
    yield "magnification", so*thin[0]+si*f, thin[1], -thin[1]

    r, v, d, n = symbols("R1 R2 d n")
    yield "refraction", det(surface(i, j, r)), i*j*r*r, j*j*r*r
    thick = product(surface(n, 1, v), product(propagation(d), surface(1, n, r)))
    # The matrix is scaled by n*R1*R2, with air at both ends.
    yield "power", -thick[2], (n-1)*(n*(v-r)+(n-1)*d), (n-1)*n*(v-r)

    rt = product(product(mirror(r), propagation(d)), product(mirror(v), propagation(d)))
    tr, scale, g = rt[0] + rt[3], r*v, (r-d)*(v-d)
    yield "round trip", det(rt), scale*scale, scale
    yield "trace", tr, 4*g-2*scale, 4*g+2*scale
    yield "discriminant", tr*tr-4*det(rt), 16*g*(g-scale), 16*g*(g+scale)


def main():
    proved = set()
    for name, lhs, rhs, fault in identities():
        residual = (lhs - rhs).terms
        if residual:
            raise ValueError(f"{name} residual {residual}")
        if not (lhs - fault).terms:
            raise ValueError(f"{name} mutation survived")
        proved.add(name)
    count = len(proved)
    if count != 18:
        raise ValueError("incomplete polynomial suite")
    print(f"polynomial identities={count} nonzero residuals=0 mutations rejected={count}")


if __name__ == "__main__":
    main()
