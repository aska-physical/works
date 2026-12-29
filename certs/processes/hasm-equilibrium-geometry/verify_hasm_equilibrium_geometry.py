#!/usr/bin/env python3
"""Exact verification for THEOREMS_AND_DESIGN.md.

Run:  PYTHONDONTWRITEBYTECODE=1 python3 -I -B            verify_hasm_equilibrium_geometry.py
      PYTHONDONTWRITEBYTECODE=1 python3 -I -O -B         verify_hasm_equilibrium_geometry.py
      PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error   verify_hasm_equilibrium_geometry.py

Every line is tagged with the arithmetic that backs it:
  [EXACT ] fractions.Fraction / Q(sqrt5) arithmetic, no floating point
  [SYMPY ] symbolic identity (SymPy)
  [FLOAT ] floating-point witness or engineering number; never the support of a theorem
Each formula is checked against a second route that does not reuse it.
Exit codes: 0 all layers passed, 1 a check failed, 2 SymPy missing (exact layer only).
"""
import ast
import hashlib
import math
import os
import sys
from fractions import Fraction as F
from math import gcd

sys.dont_write_bytecode = True
try:
    import sympy as sp
except ImportError:
    sp = None

LINES = []
COUNT = {"EXACT": 0, "SYMPY": 0, "FLOAT": 0, "NEGCTL": 0}


def out(text=""):
    LINES.append(text)
    print(text)


def require(cond, msg):
    if not bool(cond):
        raise RuntimeError("CHECK FAILED: " + msg)


def ok(kind, tag, text):
    COUNT[kind] += 1
    out("[%-6s] %-4s %s" % (kind, tag, text))


def must_fail(tag, text, fn):
    """Negative control: fn must raise RuntimeError through require()."""
    try:
        fn()
    except RuntimeError:
        COUNT["NEGCTL"] += 1
        out("[NEGCTL] %-4s rejected as it must be: %s" % (tag, text))
        return
    raise RuntimeError("NEGATIVE CONTROL PASSED BUT SHOULD FAIL: " + tag + " " + text)


# ------------------------------------------------------------------ exact helpers
def solve(A, b):
    n = len(b)
    M = [[F(x) for x in A[i]] + [F(b[i])] for i in range(n)]
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        require(p is not None, "singular linear system")
        M[c], M[p] = M[p], M[c]
        inv = 1 / M[c][c]
        M[c] = [x * inv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [M[i][n] for i in range(n)]


def positive_definite(A):
    """Exact LDL^T pivots of a symmetric rational matrix."""
    M = [row[:] for row in A]
    n = len(M)
    for c in range(n):
        if M[c][c] <= 0:
            return False
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            if f != 0:
                for k in range(c, n):
                    M[r][k] -= f * M[c][k]
    return True


def p_eval(p, x):
    acc = F(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def p_int(p):
    return [F(0)] + [c / (i + 1) for i, c in enumerate(p)]


def p_mul(p, q):
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


class Q5:
    """a + b*sqrt(5), a and b rational."""
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = F(a), F(b)

    @staticmethod
    def of(x):
        return x if isinstance(x, Q5) else Q5(x)

    def __add__(self, o):
        o = Q5.of(o)
        return Q5(self.a + o.a, self.b + o.b)
    __radd__ = __add__

    def __neg__(self):
        return Q5(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-Q5.of(o))

    def __rsub__(self, o):
        return Q5.of(o) - self

    def __mul__(self, o):
        o = Q5.of(o)
        return Q5(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__

    def inv(self):
        n = self.a ** 2 - 5 * self.b ** 2
        return Q5(self.a / n, -self.b / n)

    def __truediv__(self, o):
        return self * Q5.of(o).inv()

    def __eq__(self, o):
        o = Q5.of(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def sign(self):
        a, b = self.a, self.b
        if b == 0:
            return (a > 0) - (a < 0)
        if a == 0:
            return 1 if b > 0 else -1
        if (a > 0) == (b > 0):
            return 1 if a > 0 else -1
        d = a * a - 5 * b * b
        return (1 if a > 0 else -1) if d > 0 else (1 if b > 0 else -1)

    def pw(self, n):
        r = Q5(1)
        for _ in range(n):
            r = r * self
        return r


PHI = Q5(F(1, 2), F(1, 2))


# =============================================================== A. strip / wall
def section_A():
    out("\n== A. Strip (thin wall): exact single-pass pre-compensation ==")
    # A1 general layer-removal identity, bottom-referenced equilibrium
    if sp:
        h, E, N, G, s = sp.symbols("h E N G s")
        e, c = sp.symbols("e c")
        sol = sp.solve([N + E * (e * h - c * h**2 / 2), G + E * (e * h**2 / 2 - c * h**3 / 3)], [e, c], dict=True)[0]
        cc, ee = sol[c], sol[e]
        total = sp.diff(cc, h) + sp.diff(cc, N) * s + sp.diff(cc, G) * h * s
        surf = s + E * (ee - cc * h)
        require(sp.simplify(total - 6 * surf / (E * h**2)) == 0, "A1")
        ok("SYMPY", "A1", "d(w'')/dh = 6 sigma_s/(E' h^2) for EVERY profile; sigma_s = relaxed surface stress (Treuting-Read)")

    # A2 parabolic profile => curvature exactly linear in removed depth
    def curvature(profile, h, Ep):
        # independent route: 2x2 force/moment balance about the bottom face
        n0 = p_eval(p_int(profile), h)
        n1 = p_eval(p_int(p_mul(profile, [F(0), F(1)])), h)
        _, curv = solve([[Ep * h, -Ep * h**2 / 2], [Ep * h**2 / 2, -Ep * h**3 / 3]], [-n0, -n1])
        return curv
    H, Ep, sk = F(2), F(128900), F(200)
    parab = [sk, -6 * sk / H, 6 * sk / H**2]
    require(p_eval(p_int(parab), H) == 0 and p_eval(p_int(p_mul(parab, [F(0), F(1)])), H) == 0, "A2 self-equilibrated")
    k2 = 6 * sk / (Ep * H**2)
    for i in range(1, 40):
        d = H * F(i, 40)
        require(curvature(parab, H - d, Ep) == -k2 * d, "A2 linear law at depth %s" % d)
    ok("EXACT", "A2", "parabolic self-equilibrated stress: w'' = -k^2 delta EXACTLY for all 0<delta<H, k^2 = 6 sigma_sk/(E' H^2)")

    def cubic_control():
        cub = [F(0), F(1), F(-3), F(2)]          # z(1-z)(1-2z) type, H=1
        n0, n1 = p_eval(p_int(cub), F(1)), p_eval(p_int(p_mul(cub, [F(0), F(1)])), F(1))
        prof = [cub[0] - (4 * n0 - 6 * n1), cub[1] - (12 * n1 - 6 * n0), cub[2], cub[3]]
        a, b = curvature(prof, F(3, 4), F(1)), curvature(prof, F(1, 2), F(1))
        require(b == 2 * a, "cubic profile is not linear")
    must_fail("A2n", "a cubic self-equilibrated profile does NOT give the linear law", cubic_control)

    # A3 secant law, symbolic
    if sp:
        x, L, k, d0 = sp.symbols("x L k d0", positive=True)
        dstar = d0 * sp.cos(k * x) / sp.cos(k * L / 2)
        # y'' = w'' + h'' = -k^2 delta - delta''
        require(sp.simplify(-k**2 * dstar - sp.diff(dstar, x, 2)) == 0, "A3 flat")
        require(sp.simplify(dstar.subs(x, L / 2) - d0) == 0, "A3 datum")
        w = sp.integrate(sp.integrate(-k**2 * d0, x), x)
        w = w - w.subs(x, L / 2)
        require(sp.simplify(w.subs(x, 0) - k**2 * d0 * L**2 / 8) == 0, "A3 naive")
        ke, u = sp.symbols("k_e u", positive=True)
        de = d0 * sp.cos(ke * x) / sp.cos(ke * L / 2)
        yerr = d0 - de + (1 + u) * (de - d0)     # w for true k^2=(1+u)k_e^2, plus -delta+d0
        require(sp.simplify(sp.diff(yerr, x, 2) - (-(1 + u) * ke**2 * de - sp.diff(de, x, 2))) == 0, "A3 mismatch ODE")
        require(sp.simplify(yerr - u * (de - d0)) == 0 and sp.simplify(yerr.subs(x, L / 2)) == 0, "A3 mismatch")
        ok("SYMPY", "A3", "delta* = d0 cos(kx)/cos(kL/2) lands flat in ONE pass; naive uniform cut misses by k^2 d0 L^2/8")
        ok("SYMPY", "A3u", "stress misjudged by a fraction u leaves exactly u*d0*(sec(k_e L/2)-1)")

    # A4 recut loop = Neumann series of sec
    def picard(theta2, steps):
        """delta_{n+1} = d0 + w[delta_n], w''=-theta2*delta_n, w(+-1)=0 (half-length 1, d0=1)."""
        d, centre = [F(1)], [F(1)]
        for _ in range(steps):
            w = p_int(p_int([-theta2 * q for q in d]))
            w[0] -= p_eval(w, F(1))
            w[0] += 1
            d = w
            centre.append(d[0])
        return centre
    cos = [F((-1) ** n, math.factorial(2 * n)) for n in range(14)]
    sec = [F(1)]
    for n in range(1, 14):
        sec.append(-sum(cos[j] * sec[n - j] for j in range(1, n + 1)))
    for th2 in (F(1), F(4), F(3, 7)):
        cen = picard(th2, 12)
        for n in range(13):
            require(cen[n] == sum(sec[j] * th2**j for j in range(n + 1)), "A4 partial sums")
    ratio = sec[9] / sec[8]
    require(4 * F(113, 355) ** 2 < ratio < 4 * F(106, 333) ** 2, "A4 radius of convergence")
    ok("EXACT", "A4", "measure-recut iterates = partial sums of sec(theta), theta=kL/2; term ratio -> 4 theta^2/pi^2 = Pi_strip")
    sub, sup = picard(F(1), 12), picard(F(4), 12)
    require(all(sub[i + 1] - sub[i] < (sub[i] - sub[i - 1]) for i in range(1, 12)), "A4 subcritical")
    require(all(sup[i + 1] - sup[i] > (sup[i] - sup[i - 1]) for i in range(2, 12)), "A4 supercritical")
    ok("EXACT", "A4b", "matched pair: kL=2 (<pi) corrections shrink every pass; kL=4 (>pi) corrections grow every pass")
    must_fail("A4n", "claim that the kL=4 recut loop settles",
              lambda: require(sup[12] - sup[11] < sup[3] - sup[2], "diverges"))

    # A5 obstruction at kL = pi, factor two vs Euler, best-fit datum
    if sp:
        A, B, x = sp.symbols("A B x")
        gen = A * sp.cos(sp.pi * x) + B * sp.sin(sp.pi * x)        # L=1, k=pi
        require(sp.solve([gen.subs(x, 0) - 1, gen.subs(x, 1) - 1], [A, B], dict=True) == [], "A5")
        ok("SYMPY", "A5", "at kL=pi NO cut profile lands a flat target with equal end stock (inconsistent boundary system)")
        Ep, H, L, k = sp.symbols("Ep H L k", positive=True)
        s_comp = sp.solve(sp.Eq(6 * A / (Ep * H**2), k**2), A)[0]
        s_euler = (Ep * H**3 / 12) * k**2 / H
        require(sp.simplify(s_comp / s_euler - 2) == 0, "A6")
        ok("SYMPY", "A6", "critical surface stress = exactly 2 x Euler buckling stress of the same wall, at every wavelength")
        e2 = sp.cos(2 * sp.pi * x / L)
        lim = (x, -L / 2, L / 2)
        require(sp.integrate(e2, lim) == 0 and sp.integrate(x * e2, lim) == 0, "A7")
        require(sp.simplify(e2 + sp.diff(e2, x, 2) / (2 * sp.pi / L) ** 2) == 0, "A7b")
        ok("SYMPY", "A7", "best-fit-line datum moves the first critical mode from kL=pi to kL=2pi: 4x more stress tolerated")

        z, al = sp.symbols("z alpha", positive=True)       # layer height, angle(surface normal, build axis)
        rise, run = z, z * sp.cos(al) / sp.sin(al)
        require(sp.simplify((rise * run) ** 2 / (rise**2 + run**2) - (z * sp.cos(al)) ** 2) == 0, "A9 staircase")
        x, L, k, d0 = sp.symbols("x L k d0", positive=True)
        dc = d0 * sp.cosh(k * x) / sp.cosh(k * L / 2)      # compressive skin: w'' = +k^2 delta
        require(sp.simplify(k**2 * dc - sp.diff(dc, x, 2)) == 0 and sp.simplify(dc.subs(x, L / 2) - d0) == 0, "A9 compressive")
        require(sp.simplify(dc.subs(x, 0) * sp.cosh(k * L / 2) - d0) == 0, "A9 minimum stock")
        ok("SYMPY", "A9", "staircase depth = z cos(alpha); compressive skin: delta* = d0 cosh(kx)/cosh(kL/2), so end stock d0 >= z cos(alpha) cosh(kL/2)")

    # A8 damping cannot rescue a supercritical mode
    for P in (F(2, 5), F(9, 10), F(11, 10), F(3), F(-3)):
        stable = [w for w in (F(i, 50) for i in range(1, 200)) if abs(1 - w * (1 - P)) < 1]
        require((len(stable) > 0) == (P < 1), "A8")
    ok("EXACT", "A8", "relaxation factor omega: error factor 1-omega(1-P); some omega>0 converges iff P<1 (never when supercritical)")


# =============================================================== B. closed sphere, uniform cut
def section_B():
    out("\n== B. Closed spherical shell, uniform cut: exact nonlinear solution ==")
    # skin profile: w(h) = Lam (H-h)/h,  Lam = R sigma_t/Ebar
    H, Lam, T = F(2), F(1, 4), F(7, 5)
    Phi = lambda h: T - Lam * (H - h) / h
    # independent route to w(h): zero membrane force in an explicit two-zone stress profile
    def w_force(h, Ebar=F(1000), R=F(100)):
        st = Lam * Ebar / R
        n_kept = -st * (H - h)                      # full-thickness resultant is zero
        return -R * n_kept / (Ebar * h)
    require(all(w_force(F(j, 10)) == Lam * (H - F(j, 10)) / F(j, 10) for j in range(1, 21)), "B0")
    disc = (T + Lam) ** 2 - 4 * Lam * H
    root = F(17, 20)
    require(root**2 == disc, "B1 disc")
    hp, hm = (T + Lam + root) / 2, (T + Lam - root) / 2
    require(hp == F(5, 4) and hm == F(2, 5), "B1 roots")
    require(hp + w_force(hp) == T, "B1 landing")
    naive = T + w_force(T) - T
    ok("EXACT", "B1", "H=2, Lam=1/4, target 7/5 mm: cut to h*=5/4 lands EXACTLY on 7/5; naive cut misses by %s mm = %.1f um"
       % (naive, float(naive * 1000)))
    q = hm / hp
    require(q == Lam * H / hp**2 == F(8, 25), "B2 multiplier")
    h, c0 = T, (T - hp) / (T - hm)
    for n in range(12):
        require((h - hp) / (h - hm) == q**n * c0, "B2 cross-ratio")
        h = Phi(h)
    ok("EXACT", "B2", "recut loop is a Moebius map; (h_n-h+)/(h_n-h-) = q^n (...) with q = h-/h+ = 8/25 (checked n=0..11)")
    # fold
    H2, L2 = F(4), F(1)
    Tmin = 2 * F(2) - L2                             # sqrt(Lam H) = 2
    F2 = lambda h: h + L2 * (H2 - h) / h
    require(F2(F(2)) == Tmin and all(F2(F(j, 25)) >= Tmin for j in range(1, 101)), "B3 AM-GM floor")
    ok("EXACT", "B3", "lowest reachable outer position T_min = 2 sqrt(Lam H) - Lam (H=4, Lam=1: T_min=3); below it NO uniform cut works")
    orbit, h = [], F(4)
    for _ in range(7):
        orbit.append(h)
        h = F(1) - L2 * (H2 - h) / h
    require(orbit[:4] == [4, 1, -2, 4] and orbit[3:7] == [4, 1, -2, 4], "B3 period 3")
    must_fail("B3n", "unreachable target T=1: loop cycles 4 -> 1 -> -2 -> 4 forever (elliptic Moebius map, period 3)",
              lambda: require(any(o == F(1) - L2 * (H2 - o) / o for o in orbit), "no fixed point"))
    # compressive skin
    Lc, Hc, Tc = F(-1, 4), F(2), F(7, 5)
    y_naive = Tc + Lc * (Hc - Tc) / Tc
    require(y_naive < Tc, "B4")
    ok("EXACT", "B4", "compressive skin (Lam=-1/4): naive cut lands %s mm BELOW target; subtractive recut cannot repair it" % (Tc - y_naive))
    # parabolic profile, polynomial law
    H, sk, R, Eb = F(2), F(300), F(100), F(170000)
    prof = [sk, -6 * sk / H, 6 * sk / H**2]
    L = R * sk / Eb
    for j in range(1, 20):
        d = F(j, 20)
        hh = H * (1 - d)
        require(-R * p_eval(p_int(prof), hh) / (Eb * hh) == L * d * (1 - 2 * d), "B5")
    ok("EXACT", "B5", "parabolic stress: w = Lam d(1-2d), d=delta/H, so d* solves 2 Lam d^2+(H-Lam)d-(H-T)=0")
    if sp:
        a, c, E, nu, r, s, sp1 = sp.symbols("a c E nu r s s1")
        # s = pre-cut radial stress at the new surface r=c, s1 = its radial derivative
        B_ = -s * a**3 * c**3 / (c**3 - a**3)
        A_ = B_ / a**3
        srr = A_ - B_ / r**3
        u = r / E * ((1 - 2 * nu) * A_ + (1 + nu) * B_ / (2 * r**3))
        ett, err = u / r, sp.diff(u, r)
        lam_, mu_ = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
        require(sp.simplify(lam_ * (err + 2 * ett) + 2 * mu_ * err - srr) == 0, "B6 Hooke")
        sth = lam_ * (err + 2 * ett) + 2 * mu_ * ett
        require(sp.simplify(sp.diff(srr, r) + 2 * (srr - sth) / r) == 0, "B6 equilibrium")
        require(sp.simplify(srr.subs(r, a)) == 0 and sp.simplify(srr.subs(r, c) + s) == 0, "B6 tractions")
        uc = u.subs(r, c)
        closed = -s * c * ((1 - 2 * nu) * c**3 + (1 + nu) * a**3 / 2) / (E * (c**3 - a**3))
        require(sp.simplify(uc - closed) == 0, "B6 closed")
        hoop = (s + c * sp1 / 2) + sth.subs(r, c)           # surface hoop stress after relaxation
        dudc = sp.diff(u, c) + sp.diff(u, s) * sp1          # d/dc at fixed material radius
        unit = c * ((1 - 2 * nu) * c**3 + (1 + nu) * a**3 / 2) / (E * (c**3 - a**3))   # u(c) per unit surface traction
        require(sp.simplify(dudc.subs(r, c) - (-2 * hoop / c) * unit) == 0, "B6 layer principle")
        ok("SYMPY", "B6", "thick sphere (3D Lame, any h/R): u(c) closed form, and removal = surface traction -2 sigma_s/c (Layer Principle)")
        t = sp.symbols("t", positive=True)
        coef = (closed / (-s)).subs({a: 1, c: 1 + t}) * 2 * E * t
        require(sp.simplify(sp.limit(coef, t, 0) - (1 - nu)) == 0, "B7")
        ok("SYMPY", "B7", "thin limit of the 3D solution reproduces the shell law w = -R N/(Ebar h)")


# =============================================================== C. closed sphere, all harmonics
def inv_shell(l, nu, rho):
    """1/Pi_l from the closed-form Koiter-Budiansky-Sanders symbol, rho=h/R."""
    L = F(l * (l + 1))
    br = L * ((1 - nu) + rho / 2 * (L - 1 - nu)) / ((1 - nu**2) + rho**2 / 12 * ((L - 1) ** 2 - nu**2)) - 1
    return (1 - nu**2) / (L - 1 - nu) * br


def inv_3d(l, nu, N):
    """1/Pi_l from 3D linear elasticity (no shell theory): hollow sphere, mid-radius 1, h=1/N.

    Four spheroidal Navier solutions r^a; outer traction (-2 s/Ro, s/Ro) from the Layer Principle,
    inner face free. mu=1.
    """
    h = F(1, N)
    Ri, Ro = 1 - h / 2, 1 + h / 2
    lam, L = 2 * nu / (1 - 2 * nu), F(l * (l + 1))
    ms = []
    for a in (F(l + 1), F(l - 1), F(-l), F(-l - 2)):
        rad = ((lam + 2) * (a - 1) * (a + 2) - L, -(lam + 2) * (a - 1) * L + L * (a + 1))
        tan = ((lam + 2) * (a + 2) - a, -(lam + 2) * L + a * (a + 1))
        pick = rad if rad != (0, 0) else tan
        u, v = -pick[1], pick[0]
        require(rad[0] * u + rad[1] * v == 0 and tan[0] * u + tan[1] * v == 0, "Navier residual")
        require((u, v) != (0, 0), "trivial mode")
        ms.append((int(a), u, v))
    srr = lambda a, u, v, r: (lam * (u * (a + 2) - L * v) + 2 * u * a) * r ** (a - 1)
    srt = lambda a, u, v, r: ((a - 1) * v + u) * r ** (a - 1)
    A = [[f(*m, r) for m in ms] for r in (Ro, Ri) for f in (srr, srt)]
    c = solve(A, [-2 / Ro, 1 / Ro, 0, 0])
    U = sum(ci * m[1] * Ro ** m[0] for ci, m in zip(c, ms))
    return -U * 2 * (1 + nu) * h


def pi_crit_rational(nu, s):
    require(s > 0 and s * s == 2 * (1 - nu) * (2 + nu), "rational nu")
    return 2 / ((1 - nu) + s)


NU_R = ((F(0), F(2)), (F(3, 11), F(20, 11)), (F(50, 171), F(308, 171)), (F(80, 249), F(442, 249)))


def section_C():
    out("\n== C. Spherical shell, every harmonic: the critical number Pi_crit ==")
    if sp:
        lam, nu, rho, Ch, eta, sg = sp.symbols("lambda nu rho C eta sigma")
        psi, W = sp.symbols("psi W")
        p, q = eta * sg, eta * sg * rho / 2                  # R=1, h=rho, layer resultant and couple
        A = psi - W
        gg = (lam**2 - lam) * psi**2 - 2 * lam * psi * W + 2 * W**2
        tr = 2 * W - lam * psi
        En = Ch / 2 * ((1 - nu) * gg + nu * tr**2) + Ch * rho**2 / 24 * A**2 * ((1 - nu) * (lam**2 - lam) + nu * lam**2) \
            + p * tr - q * lam * A
        sol = sp.solve([sp.diff(En, psi), sp.diff(En, W)], [psi, W], dict=True)[0]
        # sigma = Pi E h/R, C = E h/(1-nu^2)  -> sigma/C = Pi (1-nu^2)
        lhs = sp.simplify(sol[W] / eta * Ch / sg)
        closed = (1 - lam * ((1 - nu) + rho / 2 * (lam - 1 - nu)) / ((1 - nu**2) + rho**2 / 12 * ((lam - 1) ** 2 - nu**2))) / (lam - 1 - nu)
        require(sp.simplify(lhs - closed) == 0, "C1")
        ok("SYMPY", "C1", "energy minimisation on S^2 gives the closed symbol S_l = 1 - Pi/Pi_l for every degree l")
        rig = En.subs({lam: 2}).subs(psi, W)
        require(sp.simplify(rig) == 0, "C2 rigid")
        require(sp.simplify(closed.subs(lam, 0) * (1 - nu**2) + (1 - nu)) == 0, "C2 l=0")
        ok("SYMPY", "C2", "l=1 rigid translation costs zero energy (excluded: datum choice); l=0 gives 1/Pi_0 = 1-nu, matching section B")
        X, b = sp.symbols("x beta", positive=True)           # x = lambda*rho/(2 beta), beta^2=3(1-nu^2)
        lim = sp.limit((-closed * (1 - nu**2)).subs(lam, 2 * b * X / rho), rho, 0)
        lim = sp.simplify(lim.subs(b, sp.sqrt(3 * (1 - nu**2))))
        g_x = ((1 - nu) + sp.sqrt(3 * (1 - nu**2)) * X) / (1 + X**2)
        require(sp.simplify(lim - g_x) == 0, "C3")
        g, a_ = sp.symbols("g a", positive=True)
        gm = (a_ + sp.sqrt(a_**2 + b**2)) / 2
        require(sp.simplify(sp.discriminant(g * (1 + X**2) - a_ - b * X, X).subs(g, gm)) == 0, "C3 max")
        require(sp.expand((1 - nu) ** 2 + 3 * (1 - nu**2) - 2 * (1 - nu) * (2 + nu)) == 0, "C3 radicand")
        ok("SYMPY", "C3", "thin limit + maximisation: Pi_crit = 2/[(1-nu)+sqrt(2(1-nu)(2+nu))],  Pi = sigma_s R/(E h)")
        xs = b / (2 * gm)
        # maximum attained at x* = beta/(2g), for all a, beta (hence all nu)
        require(sp.simplify((a_ + b * xs) / (1 + xs**2) - gm) == 0, "C4 argmax")
        # Pi_buckling = 1/beta, Pi_crit = 1/gm. With a = r cos(theta), beta = r sin(theta), t = tan(theta/2):
        t = sp.symbols("t", positive=True)
        half = {a_: (1 - t**2) / (1 + t**2), b: 2 * t / (1 + t**2)}
        require(sp.simplify((a_**2 + b**2).subs(half) - 1) == 0, "C4 radius")        # so sqrt(a^2+beta^2) = r = 1
        require(sp.simplify(half[b] / ((half[a_] + 1) / 2) - 2 * t) == 0, "C4 angle")
        require(sp.simplify(3 * (1 - nu**2) / (1 - nu) ** 2 - 3 * (1 + nu) / (1 - nu)) == 0, "C4 tan^2")
        # critical degree: lambda* = 2 beta x* R/h = beta^2/gm R/h = 3(1-nu^2) Pi_crit R/h
        require(sp.simplify(2 * b * xs - b**2 / gm) == 0, "C4 degree")
        ok("SYMPY", "C4", "Pi_crit / Pi_buckling = 2 tan(theta/2), tan(theta)=sqrt(3(1+nu)/(1-nu)); critical l(l+1) = 3(1-nu^2) Pi_crit R/h")
    vals = [pi_crit_rational(n, s) for n, s in NU_R]
    require(vals[0] == F(2, 3) and vals[1] == F(11, 14) and vals[2] == F(114, 143), "C5")
    ok("EXACT", "C5", "rational cases: nu=0 -> 2/3, nu=3/11 -> 11/14, nu=50/171 -> 114/143, nu=80/249 -> %s" % vals[3])
    must_fail("C5n", "Pi_crit confused with the classical buckling value (nu=0: 1/sqrt3)",
              lambda: require(vals[0] ** 2 == F(1, 3), "different numbers"))

    out("         3D elasticity (exact rational solve, no shell theory) against the closed form:")
    out("            nu     R/h   l*   Pi_crit(3D)   closed form   (3D/closed-1)*(R/h)")
    for nu, s in NU_R:
        pc = pi_crit_rational(nu, s)
        for N in (25, 50, 100, 200):
            l0 = math.isqrt(int(3 * (1 - nu**2) * pc * N))      # integer arithmetic; only sets the scan range
            best, arg = max((inv_3d(l, nu, N), l) for l in range(2, 2 * l0 + 6))
            rel = (1 / best / pc - 1) * N
            require(abs(rel) < F(3, 5), "C6 convergence nu=%s N=%d" % (nu, N))
            out("        %7s  %4d  %3d   %.6f      %.6f      %+.3f" % (nu, N, arg, float(1 / best), float(pc), float(rel)))
    ok("EXACT", "C6", "|Pi_crit(3D)/Pi_crit - 1| < 0.6 h/R in all 16 cases: Pi_crit is not an artefact of shell theory")

    # exact singular witness
    nu, N = F(3, 11), 100
    for name, inv in (("shell", inv_shell(14, nu, F(1, N))), ("3D", inv_3d(14, nu, N))):
        S = lambda Pi: 1 - Pi * inv
        P0 = 1 / inv
        require(S(P0) == 0 and S(P0 * F(99, 100)) > 0 > S(P0 * F(101, 100)), "C7 " + name)
    ok("EXACT", "C7", "R/h=100, nu=3/11, l=14: S_l=0 exactly at Pi_l in both models, sign flips across it (29 = 2l+1 unreachable shapes)")
    must_fail("C7n", "solving S_l * eta = 1 at the critical point", lambda: solve([[1 - inv * P0]], [1]))

    # matched loop: recut vs single pass on one mode
    for P, conv in ((F(2, 5), True), (F(11, 10), False)):
        T_l, eta, errs = F(1), F(0), []
        eta = T_l
        for _ in range(10):
            y = (1 - P) * eta
            errs.append(abs(T_l - y))
            eta += T_l - y
        require(errs == [abs(P) ** (n + 1) for n in range(10)], "C8 power law")
        require((errs[-1] < errs[0]) == conv, "C8")
        require((1 - P) * (T_l / (1 - P)) == T_l, "C8 single pass")
    ok("EXACT", "C8", "per mode: n recuts leave P^(n+1), P=Pi/Pi_l; one compensated cut 1/(1-P) leaves 0 (P=2/5 decays, 11/10 grows)")
    for P in (F(1, 5), F(2, 5), F(4, 5), F(-2, 5)):
        for u in (F(1, 20), F(1, 10), F(1, 5)):
            res = (1 - P * (1 + u)) / (1 - P) - 1
            require(res == -u * P / (1 - P) and abs(P / res) == (1 - P) / u, "C9")
    ok("EXACT", "C9", "stress known to fraction u: improvement over naive cut = (1-P)/u exactly; compensation helps iff u < 1-P")

    # C10 nonuniform stress: solvable iff-type bound uses only the tensile part
    nu, s = F(3, 11), F(20, 11)
    pc, rho = pi_crit_rational(nu, s), F(1, 50)
    degs = [0] + list(range(2, 25))
    leg = [[F(1)], [F(0), F(1)]]
    for n in range(1, 25):
        a = p_mul([F(0), F(2 * n + 1, n + 1)], leg[n])
        for i, c in enumerate(leg[n - 1]):
            a[i] -= F(n, n + 1) * c
        leg.append(a)

    def integ(p):
        return sum(2 * c / (i + 1) for i, c in enumerate(p) if i % 2 == 0)

    def matrix(sig, sign):
        rows = []
        for i in degs:
            row = []
            for j in degs:
                v = -sign * integ(p_mul(p_mul(leg[i], leg[j]), sig))
                if i == j:
                    v += F(2, 2 * i + 1) / inv_shell(i, nu, rho)
                row.append(v)
            rows.append(row)
        return rows
    cs = F(19, 20) * pc
    sig = [cs, F(0), -4 * cs]                      # tensile max 0.95 Pi_crit, compressive to -2.85 Pi_crit
    require(positive_definite(matrix(sig, 1)), "C10 solvable")
    require(not positive_definite(matrix(sig, -1)), "C10 loop diverges")
    require(not positive_definite(matrix([F(6, 5) * pc], 1)), "C10 supercritical")
    ok("EXACT", "C10", "non-uniform stress (tension 0.95, compression -2.85 Pi_crit): direct solve well-posed, yet recut loop has an eigenvalue < -1")


# =============================================================== D. general curvature, anisotropic stress
def section_D():
    out("\n== D. General shells: Gaussian curvature and stress anisotropy ==")
    if sp:
        U, V, W, k, kn, kt, knt, nu, snn, stt, snt, eta, E, h = sp.symbols("U V W k k_n k_t k_nt nu s_nn s_tt s_nt eta E h")
        C, D = E * h / (1 - nu**2), E * h**3 / (12 * (1 - nu**2))
        enn, ett, g, chi = k * U + kn * W, kt * W, k * V + 2 * knt * W, k**2 * W
        En = C / 2 * (enn**2 + ett**2 + 2 * nu * enn * ett + (1 - nu) / 2 * g**2) + D / 2 * chi**2 \
            + eta * (snn * enn + stt * ett + snt * g + h / 2 * snn * chi)
        r = sp.solve([sp.diff(En, v) for v in (U, V, W)], [U, V, W], dict=True)[0][W]
        claim = -eta * ((stt - nu * snn) * kt + h * k**2 / 2 * snn) / (D * k**4 + E * h * kt**2)
        require(sp.simplify(r - claim) == 0, "D1")
        ok("SYMPY", "D1", "wave along n: only the curvature k_t ACROSS n matters; shear stress and k_n, k_nt drop out identically")
        flat = sp.simplify((1 + claim / eta).subs(kt, 0))
        crit = sp.solve(flat, snn)[0]
        require(sp.simplify(crit - 2 * D * k**2 / h) == 0, "D2")
        ok("SYMPY", "D2", "K<=0 shells have a direction with k_t=0: threshold falls to 2 sigma_Euler ~ h^2/L^2 (no size-free protection)")
    # D3: K>0 threshold governed by smallest principal curvature
    nu, s = F(3, 11), F(20, 11)
    pc = pi_crit_rational(nu, s)
    beta2 = 3 * (1 - nu**2)
    k1, k2 = F(1, 50), F(1, 200)
    gain = lambda kt, y: ((1 - nu) + y) / (1 + y * y / beta2) / kt      # E h x gain of D1, y = beta x (rational)
    top, ystar = 1 / (pc * k2), beta2 * pc / 2
    require(gain(k2, ystar) == top, "D3 attained")
    for i in range(0, 21):                         # every direction x wavelength sample stays below the attained maximum
        kt = k1 * F(i, 20) + k2 * F(20 - i, 20)
        require(all(gain(kt, F(j, 10)) <= top for j in range(0, 200)), "D3 bound")
    ok("EXACT", "D3", "K>0 shells: threshold is sigma_s/(E h kappa_min) < Pi_crit(nu), set by the SMALLER principal curvature")
    # D4: anisotropic criterion is convex in cos^2 -> worst direction is principal. Exact test by squares.
    def F_sq_le(a, b2, t):
        """(a+sqrt(a^2+b2))/2 <= t, exact for rational a, b2>=0, t."""
        return 2 * t - a >= 0 and (2 * t - a) ** 2 >= a * a + b2

    def upper(a, b2):
        """rational upper bound of (a+sqrt(a^2+b2))/2, tight to 1e-12."""
        v = a * a + b2
        S = 10**12
        r = math.isqrt(int(v * S * S)) + 1
        return (a + F(r, S)) / 2
    for s1, s2 in ((F(1), F(1)), (F(1), F(0)), (F(3), F(1)), (F(1), F(-1)), (F(2), F(-3)), (F(-1), F(-2))):
        ends = max(upper(sb - nu * sa, beta2 * sa * sa) for sa, sb in ((s1, s2), (s2, s1)))
        for i in range(41):
            c = F(i, 40)
            sa, sb = s1 * c + s2 * (1 - c), s2 * c + s1 * (1 - c)
            require(F_sq_le(sb - nu * sa, beta2 * sa * sa, ends), "D4")
    ok("EXACT", "D4", "anisotropic stress: worst direction is a principal stress axis (convexity; 6 stress states x 41 directions)")


# =============================================================== E. spherical designs
def dfact(n):
    return 1 if n <= 0 else n * dfact(n - 2)


def sphere_mean(a, b, c):
    if a % 2 or b % 2 or c % 2:
        return F(0)
    return F(dfact(a - 1) * dfact(b - 1) * dfact(c - 1), dfact(a + b + c + 1))


def strength(pts, wts, tmax=8):
    """Largest t with all monomial moments of degree 1..t exact (points share one squared norm)."""
    n2 = pts[0][0] * pts[0][0] + pts[0][1] * pts[0][1] + pts[0][2] * pts[0][2]
    for d in range(1, tmax + 1):
        for a in range(d + 1):
            for b in range(d + 1 - a):
                c = d - a - b
                m = Q5(0)
                for w, p in zip(wts, pts):
                    m = m + w * (p[0].pw(a) * p[1].pw(b) * p[2].pw(c))
                target = sphere_mean(a, b, c) * n2.pw(d // 2) if d % 2 == 0 else Q5(0)
                if not m == target:
                    return d - 1
    return tmax


def solids():
    o, one, f, g = Q5(0), Q5(1), PHI, PHI - 1
    pm = (1, -1)
    tetra = [(one, one, one), (one, -one, -one), (-one, one, -one), (-one, -one, one)]
    octa = [tuple(s * one if i == j else o for j in range(3)) for i in range(3) for s in pm]
    cube = [(a * one, b * one, c * one) for a in pm for b in pm for c in pm]
    ico, dod = [], list(cube)
    for a in pm:
        for b in pm:
            ico += [(o, a * one, b * f), (a * one, b * f, o), (b * f, o, a * one)]
            dod += [(o, a * g, b * f), (a * g, b * f, o), (b * f, o, a * g)]
    return {"tetrahedron": tetra, "octahedron": octa, "cube": cube, "icosahedron": ico, "dodecahedron": dod}


def inertia(pts, wts):
    M = [[Q5(0)] * 3 for _ in range(3)]
    for w, p in zip(wts, pts):
        r2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2]
        for i in range(3):
            for j in range(3):
                M[i][j] = M[i][j] + w * ((r2 if i == j else Q5(0)) - p[i] * p[j]) / r2
    return M


def balanced(pts, wts):
    com = [sum((w * p[i] for w, p in zip(wts, pts)), Q5(0)) for i in range(3)]
    M = inertia(pts, wts)
    return all(c == 0 for c in com) and all(M[i][j] == (F(2, 3) if i == j else 0) for i in range(3) for j in range(3))


def solid_legendre(l, t, n2):
    """rho^l P_l(t/rho) with rho^2=n2, polynomial in t and n2 (works for odd l too)."""
    a, b = Q5(1), t
    if l == 0:
        return a
    for n in range(1, l):
        a, b = b, (F(2 * n + 1, n + 1) * t) * b - F(n, n + 1) * n2 * a
    return b


def section_E():
    out("\n== E. Spherical t-designs: balance, harmonic cancellation, golden-angle failure ==")
    S = solids()
    expect = {"tetrahedron": 2, "octahedron": 3, "cube": 3, "icosahedron": 5, "dodecahedron": 5}
    dot = lambda p, q: p[0] * q[0] + p[1] * q[1] + p[2] * q[2]
    out("            solid          N   t   first live l   strength A_l there")
    for name, pts in S.items():
        N = len(pts)
        w = [F(1, N)] * N
        t = strength(pts, w)
        require(t == expect[name], "E1 " + name)
        require(balanced(pts, w), "E2 " + name)
        n2 = dot(pts[0], pts[0])
        amps = []
        for l in range(1, 9):                       # independent route: Legendre double sums
            a = sum((solid_legendre(l, dot(p, q), n2 * n2) for p in pts for q in pts), Q5(0))
            amps.append(a / (N * N) / (n2.pw(l)))
        live = next(i + 1 for i, a in enumerate(amps) if not a == 0)
        require(live == t + 1 and all(a == 0 for a in amps[:t]), "E3 " + name)
        val = amps[live - 1]
        require(val.b == 0, "E3 rational")
        out("            %-13s %2d   %d       %d          %s" % (name, N, t, live, val.a))
    ok("EXACT", "E1", "design strengths 2,3,3,5,5 proved by all monomial moments; each fails at t+1")
    ok("EXACT", "E2", "all five: centre of mass 0 and inertia tensor = (2/3) M R^2 I_3 exactly")
    ok("EXACT", "E3", "Legendre double sums vanish for 1<=l<=t and not at t+1 (second route, same strengths)")

    pts = S["octahedron"] + S["cube"]
    # bring to common norm^2=3 is irrational for the octahedron, so test the weighted 14-point rule by scaled moments
    def mom(a, b, c):
        d = a + b + c
        if d % 2:
            return None
        o = sum((p[0].pw(a) * p[1].pw(b) * p[2].pw(c) for p in S["octahedron"]), Q5(0)) * F(1, 15)
        q = sum((p[0].pw(a) * p[1].pw(b) * p[2].pw(c) for p in S["cube"]), Q5(0)) * F(3, 40) / F(3) ** (d // 2)
        return o + q
    require(all(mom(a, b, d - a - b) == sphere_mean(a, b, d - a - b)
                for d in (2, 4) for a in range(d + 1) for b in range(d + 1 - a)), "E4")
    require(len(pts) == 14 and not mom(6, 0, 0) == sphere_mean(6, 0, 0), "E4 sharp")
    ok("EXACT", "E4", "two-mass rule octahedron(1/15)+cube(3/40): strength exactly 5 with 14 points (odd degrees vanish by symmetry)")

    ico = S["icosahedron"]
    must_fail("E5a", "icosahedral rotor with one mass missing is still balanced",
              lambda: require(balanced(ico[1:], [F(1, 11)] * 11), "unbalanced"))
    moved = [(Q5(1), PHI, Q5(0))] + ico[1:]         # swap a vertex to an occupied site
    must_fail("E5b", "icosahedral rotor with one mass on the wrong site is still balanced",
              lambda: require(balanced(moved, [F(1, 12)] * 12), "unbalanced"))
    ring = [(Q5(1), Q5(0), Q5(0)), (Q5(-1), Q5(0), Q5(0)), (Q5(0), Q5(1), Q5(0)), (Q5(0), Q5(-1), Q5(0))]
    require(strength(ring, [F(1, 4)] * 4) == 1, "E5c")
    must_fail("E5c", "statically balanced equatorial ring (t=1) also has isotropic inertia",
              lambda: require(balanced(ring, [F(1, 4)] * 4), "anisotropic"))

    # E9 gyroscopic torque omega x (I omega), exact, per unit M R^2
    def gyro(pts, om):
        N = len(pts)
        M = inertia(pts, [F(1, N)] * N)
        Lv = [sum((M[i][j] * om[j] for j in range(3)), Q5(0)) for i in range(3)]
        return [om[1] * Lv[2] - om[2] * Lv[1], om[2] * Lv[0] - om[0] * Lv[2], om[0] * Lv[1] - om[1] * Lv[0]]
    spins = [tuple(Q5(c) for c in v) for v in ((1, 2, 3), (-2, 5, 7), (F(1, 3), F(-4, 5), 6))]
    require(all(c == 0 for pts in S.values() for om in spins for c in gyro(pts, om)), "E9")
    ok("EXACT", "E9", "gyroscopic torque omega x (I omega) = 0 for all five solids and oblique spins: no torque-free wobble about any axis")
    must_fail("E9n", "statically balanced ring (t=1) is also free of gyroscopic torque",
              lambda: require(all(c == 0 for c in gyro(ring, spins[0])), "wobbles"))

    # golden-angle spiral
    for N in range(1, 400):
        z2 = sum(F(N - 1 - 2 * i, N) ** 2 for i in range(N)) / N
        require(z2 == F(1, 3) - F(1, 3 * N * N) and z2 != F(1, 3), "E6")
    ok("EXACT", "E6", "golden-angle spiral: mean z^2 = 1/3 - 1/(3N^2), never 1/3, so it is NOT a 2-design for any N (checked N<400)")
    if sp:
        i, n = sp.symbols("i n", positive=True, integer=True)
        s = sp.summation(((n - 1 - 2 * i) / n) ** 2, (i, 0, n - 1)) / n
        require(sp.simplify(s - (sp.Rational(1, 3) - 1 / (3 * n**2))) == 0, "E6 sym")
        ok("SYMPY", "E6s", "same identity for symbolic N")
    must_fail("E6n", "golden-angle spiral used as a 5-design substitute (N=12)",
              lambda: require(sum(F(11 - 2 * i, 12) ** 2 for i in range(12)) / 12 == F(1, 3), "not isotropic"))
    ga = 2 * math.pi * (2 - (1 + math.sqrt(5)) / 2)
    row = []
    for N in (12, 100, 1000):
        r = [math.sqrt(1 - ((N - 1 - 2 * i) / N) ** 2) for i in range(N)]
        x, y = sum(r[i] * math.cos(ga * i) for i in range(N)) / N, sum(r[i] * math.sin(ga * i) for i in range(N)) / N
        row.append("N=%d: %.2e" % (N, math.hypot(x, y)))
    ok("FLOAT", "E7", "golden-angle static imbalance |CoM|/R  " + ", ".join(row) + "  (icosahedron: exactly 0)")

    # coupled statement: identical spots at a t-design put nothing into degrees 1..t, tested at exact unit directions
    dirs = [(F(1, 3), F(2, 3), F(2, 3)), (F(2, 7), F(3, 7), F(6, 7)), (F(4, 9), F(-4, 9), F(7, 9)), (F(-6, 11), F(2, 11), F(9, 11))]
    n2 = dot(ico[0], ico[0])
    for l in range(1, 7):
        vals = [sum((solid_legendre(l, dot(p, tuple(Q5(c) for c in q)), n2) for p in ico), Q5(0)) for q in dirs]
        require(all(v == 0 for v in vals) if l <= 5 else any(not v == 0 for v in vals), "E8 l=%d" % l)
    ok("EXACT", "E8", "12 identical icosahedral cuts: removal field has zero content in l=1..5, hence zero relaxation warp there; l=6 survives")


# =============================================================== F/G. toolpaths
def section_F():
    out("\n== F. Cusp height vs toolpath length on the sphere: exact frontier ==")
    if sp:
        rho, Rc, e = sp.symbols("rho R_c epsilon", positive=True)
        A = sp.symbols("A")
        s2 = e * (2 * Rc - e) / (4 * (rho + Rc) * (rho + e))
        c = 1 - 2 * s2
        require(sp.simplify((rho + Rc) ** 2 + (rho + e) ** 2 - 2 * (rho + Rc) * (rho + e) * c - Rc**2) == 0, "F1 convex")
        s2m = e * (2 * Rc - e) / (4 * (rho - Rc) * (rho - e))
        cm = 1 - 2 * s2m
        require(sp.simplify((rho - Rc) ** 2 + (rho - e) ** 2 - 2 * (rho - Rc) * (rho - e) * cm - Rc**2) == 0, "F1 concave")
        ok("SYMPY", "F1", "exact scallop law sin^2(phi/2) = eps(2Rc-eps)/[4(rho+Rc)(rho+eps)]; concave bore = same formula with rho -> -rho")
        lead = sp.limit(4 * rho**2 * 4 * s2 / e, e, 0)         # s=2 rho phi, s^2 = 4 rho^2 phi^2 ~ 16 rho^2 s2
        require(sp.simplify(lead - 8 / (1 / Rc + 1 / rho)) == 0, "F2")
        ok("SYMPY", "F2", "small-cusp limit s^2 = 8 eps/(1/Rc + kappa), the textbook relation")
        t = sp.symbols("t", positive=True)                     # t = tan(phi/2)
        sn, cs = 2 * t / (1 + t**2), (1 - t**2) / (1 + t**2)
        require(sp.simplify((4 - 2 * (1 - cs)) / (2 * sn) - 1 / t) == 0, "F3 bound")
        require(sp.simplify((2 / sn) * t - (1 + t**2)) == 0, "F3 closed curve")
        ok("SYMPY", "F3", "connected-path bound (4pi - cap area)/(2 sin phi) = pi cot(phi/2); closed seam path 2pi/sin(phi) is sec^2(phi/2) above it")
        front = (2 * rho + e) * (2 * rho + 2 * Rc + e) / (e * (2 * Rc - e))
        require(sp.simplify(1 / s2 - 1 - front) == 0, "F3p frontier")
        slope = sp.simplify(sp.diff(s2, e) * 4 * (rho + Rc) * (rho + e) ** 2)
        require(sp.expand(slope - (2 * rho * Rc - 2 * rho * e - e**2)) == 0, "F3p monotone")
        require(sp.simplify(sp.limit(front * e, e, 0) - 2 * rho * (rho + Rc) / Rc) == 0, "F3p small cusp")
        ok("SYMPY", "F3p", "Pareto frontier L_min = pi rho sqrt[(2rho+eps)(2rho+2Rc+eps)/(eps(2Rc-eps))], strictly decreasing while eps(2rho+eps) < 2 rho Rc")
        T = sp.symbols("Theta", positive=True)
        mer = T * sp.sin(T) / (1 - sp.cos(T))
        require(sp.limit(mer, T, 0) == 2 and sp.simplify(mer.subs(T, sp.pi / 2) - sp.pi / 2) == 0, "F6")
        ok("SYMPY", "F6", "iso-parametric meridian paths cost Theta cot(Theta/2) x optimum: 2x on small caps, pi/2 on a hemisphere")

    # F4: exact attainment by sphere-filling curves (combinatorics exact, lengths via rational rotation / sympy)
    def open_path(n, m):
        a = lambda i: (-i) % n
        b = (lambda i: (2 * m - i) % n) if n % 2 else (lambda i: (2 * m + 1 - i) % n)
        ends = sum(a(i) == i for i in range(n)) + sum(b(i) == i for i in range(n))
        i, seen, useb = 0, [0], True
        while True:
            j = b(i) if useb else a(i)
            if j == i:
                break
            i = j
            seen.append(i)
            useb = not useb
        return ends == 2 and len(seen) == n and len(set(seen)) == n

    def closed_loops(n, k):
        seen, cyc = set(), 0
        for i in range(2 * n):
            if i in seen:
                continue
            cyc, j = cyc + 1, i
            while j not in seen:
                seen.add(j)
                j = 2 * n - 1 - j
                seen.add(j)
                j = (2 * k + 2 * n - 1 - j) % (2 * n)
        return cyc
    for n in range(3, 61):
        for m in range(n):
            g = gcd(m, n) if n % 2 else gcd(2 * m + 1, n)
            require(open_path(n, m) == (g == 1), "F4 open n=%d m=%d" % (n, m))
            if n <= 40:
                require(closed_loops(n, m) == gcd(m, n), "F4 closed")
    if sp:
        # telescoping: 2 sin(a) sin(2ja) = cos((2j-1)a) - cos((2j+1)a);  2 sin(a) sin((2j-1)a) = cos((2j-2)a) - cos(2ja)
        a, j = sp.symbols("a j")
        zero = lambda e: sp.simplify(sp.expand_trig(sp.expand(e))) == 0
        require(zero(2 * sp.sin(a) * sp.sin(2 * j * a) - sp.cos(2 * j * a - a) + sp.cos(2 * j * a + a)), "F5 telescoping A")
        require(zero(2 * sp.sin(a) * sp.sin(2 * j * a - a) - sp.cos(2 * j * a - 2 * a) + sp.cos(2 * j * a)), "F5 telescoping B")
        # end values for a = pi/n: odd n -> cos(n a) = -1; even n -> cos((n-1)a) = -cos a and cos(n a) = -1. With t = tan(a/2):
        odd = 2 * (cs + 1) / (2 * sn)
        even = (cs + cs) / (2 * sn) + (1 + 1) / (2 * sn)
        require(sp.simplify(odd - 1 / t) == 0 and sp.simplify(even - 1 / t) == 0, "F5 length, all n")
        ok("SYMPY", "F5", "phi=pi/n, every n>=3: open sphere-filling path has length pi cot(phi/2) = the lower bound, so it is EXACTLY optimal")
    ok("EXACT", "F4", "path is a single connected curve iff gcd condition holds (all n<=60, all rotations)")
    # ring identity in exact rational rotations
    for c, s in ((F(4, 5), F(3, 5)), (F(12, 13), F(5, 13)), (F(40, 41), F(9, 41))):
        cx, sx, tot, cm, sm = c, s, F(0), F(1), F(0)
        c2, s2 = c * c - s * s, 2 * s * c
        for m in range(1, 9):
            tot += sx
            cm, sm = cm * c - sm * s, sm * c + cm * s
            require(tot == sm * sm / s, "F7")
            cx, sx = cx * c2 - sx * s2, sx * c2 + cx * s2
    ok("EXACT", "F7", "latitude rings: sum sin((2j-1)phi) = sin^2(m phi)/sin(phi), i.e. ring length = cap area/(2 sin phi)")

    # golden lattice covering density in Q(sqrt5)
    def gram(E):
        inv = E.inv()
        q = lambda a, b: a * a * E + b * b * inv       # element with conjugates (a, b)
        return q(Q5(1), Q5(1)), q(PHI, 1 - PHI), q(PHI - 1, -PHI)
    A1 = gram(Q5(1))
    require([x == y for x, y in zip(A1, (2, 3, 3))] == [True] * 3, "F8 hex-like")
    prod1 = A1[0] * A1[1] * A1[2]
    A2 = gram(PHI)
    prod2 = A2[0] * A2[1] * A2[2]
    root5 = Q5(0, 1)
    require(A2[0] == root5 and A2[2] == root5 and A2[1] == A2[0] + A2[2], "F8 square cell")
    for E in [Q5(1) + (PHI - 1) * F(i, 20) for i in range(21)]:
        a, b, c = gram(E)
        u = a
        require(a * b * c == u * (u * u + 5), "F8 product")
        require((a + c - b).sign() >= 0, "F8 acute")
    # density/pi = R^2/area = abc/(4*area^2)/area with area=sqrt5 -> abc/(20 sqrt5)
    dmin, dmax = prod1 / (20 * root5), prod2 / (20 * root5)
    require(dmin == Q5(9) / (10 * root5) and dmax == F(1, 2), "F8 densities")
    require((dmax.a / 1) ** 2 / F(4, 27) == F(27, 16), "F8 vs hex")
    ok("EXACT", "F8", "golden-angle spots, bulk covering density ranges over [9pi/(10 sqrt5), pi/2]; worst cell square, 3 sqrt3/4 = 1.299x hexagonal")
    gold_travel = math.pi / 2 * math.sin(math.pi * (2 - (1 + math.sqrt(5)) / 2))
    ok("FLOAT", "F9", "visiting golden-angle spots in index order: mean chord %.4f R, so travel >= %.0f x optimum at phi=0.01"
       % (gold_travel, gold_travel / 0.01))
    # F10: why the bulk value has no O(1/sqrt i) correction. About a cell centre the spiral is a lattice pushed through a smooth
    # map w -> w + delta q(w) + O(delta^2), delta ~ 1/sqrt(i), q quadratic, hence EVEN. Near the worst (square) cell the vertices
    # are +-a + delta q(a), +-b + delta q(b); translate by delta q(a), write d = q(b) - q(a), b = (0, r) + delta (e, f).
    if sp:
        r, dl, d1, d2_, e1, f1 = sp.symbols("r delta d1 d2 e f")
        P, Q = (dl * (e1 + d1), r + dl * (f1 + d2_)), (dl * (d1 - e1), -r + dl * (d2_ - f1))
        cen = (P[0] ** 2 + P[1] ** 2 - r**2) / (2 * P[1])              # circumcentre (0, cen) of (r,0), (-r,0), P
        power = Q[0] ** 2 + Q[1] ** 2 - 2 * cen * Q[1] - r**2          # > 0 iff 4th vertex Q lies outside: Delaunay test
        first = lambda ex: sp.simplify(sp.diff(ex, dl).subs(dl, 0))
        require(sp.simplify(power.subs(dl, 0)) == 0 and sp.simplify(first(power) - 4 * r * f1) == 0, "F10s Delaunay switch")
        require(first(r**2 + cen**2) == 0, "F10s circumradius")
        require(sp.simplify(first(P[0] ** 2 + P[1] ** 2 - r**2) - 2 * r * (f1 + d2_)) == 0, "F10s acute test")
        ok("SYMPY", "F10s", "lattice curvature shifts neither the Delaunay switch (4rf) nor the hole radius at first order; the acute-angle test IS shifted (2r(f+d2))")

    # float witness on actual sphere points: a hole counts only if its circumscribed cap contains no other point, and the
    # scan is complete because the empty caps number exactly 2N-4 (Euler's formula for a triangulated sphere)
    ga = 2 * math.pi * (2 - (1 + math.sqrt(5)) / 2)
    fib = [1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144, 233, 377, 610]
    shapes = sorted({(m, g) for f, g in zip(fib, fib[1:]) for m in (f, g - f)})

    def scan(N):
        pts, total, bulk, acute_only, scaled, worst = [], 0, 0.0, 0.0, 0.0, (0.0, None)
        for i in range(N):
            z = (N - 1 - 2 * i) / N
            r = math.sqrt(1 - z * z)
            pts.append((r * math.cos(ga * i), r * math.sin(ga * i), z))
        for i in range(N):
            p = pts[i]
            for m, g in shapes:
                if i + g >= N:
                    break
                a, b = pts[i + m], pts[i + g]
                u0, u1, u2, v0, v1, v2 = a[0] - p[0], a[1] - p[1], a[2] - p[2], b[0] - p[0], b[1] - p[1], b[2] - p[2]
                x, y = u0 * u0 + u1 * u1 + u2 * u2, v0 * v0 + v1 * v1 + v2 * v2
                if y > 32 / N:                                          # wider than any cap of density 4
                    continue
                w = x + y - 2 * (u0 * v0 + u1 * v1 + u2 * v2)
                n0, n1, n2 = u1 * v2 - u2 * v1, u2 * v0 - u0 * v2, u0 * v1 - u1 * v0
                size = math.sqrt(n0 * n0 + n1 * n1 + n2 * n2)
                hgt = (n0 * p[0] + n1 * p[1] + n2 * p[2]) / size
                if hgt < 0:
                    size, hgt = -size, -hgt
                n0, n1, n2 = n0 / size, n1 / size, n2 / size            # cap centre
                dens = N * (1 - hgt) / 2                                # N * cap area / (4 pi)
                if dens > 4:
                    continue
                inner = N // 100 <= i < N // 2
                if inner and 2 * max(x, y, w) <= x + y + w:
                    acute_only = max(acute_only, dens)
                rad = math.sqrt(1 - hgt * hgt)
                dz = rad * math.sqrt(max(0.0, 1 - n2 * n2)) + rad * rad  # the cap lies in |z - n2| <= dz
                lo, hi = max(0, int((1 - n2 - dz) * N / 2) - 2), min(N, int((1 - n2 + dz) * N / 2) + 3)
                if any(n0 * t[0] + n1 * t[1] + n2 * t[2] > hgt + 1e-13 and q not in (i, i + m, i + g)
                       for q, t in enumerate(pts[lo:hi], lo)):
                    continue
                total += 1
                if dens > worst[0] + 1e-9:
                    worst = (dens, (i, i + m, i + g))
                if inner:
                    bulk = max(bulk, dens)
                if 25 <= i < N // 2:
                    scaled = max(scaled, (dens - math.pi / 2) * i)
        return total, bulk, acute_only, scaled, worst
    sizes = (501, 2001, 20001)
    runs = [scan(N) for N in sizes]
    for N, (total, _, _, scaled, _) in zip(sizes, runs):
        require(total == 2 * N - 4, "F10 triangulation incomplete N=%d: %d" % (N, total))
        require(scaled < 1, "F10 excess is not O(1/i) N=%d: %.3f" % (N, scaled))
    _, bulk, acute_only, _, worst = runs[-1]
    require(abs(bulk - math.pi / 2) < 0.01, "F10 got %.4f" % bulk)
    ok("FLOAT", "F10", "N=20001 real sphere points, all 2N-4 empty caps found: worst density for |z|<0.98 is %.4f vs pi/2=%.4f (excess < 1/i for i>=25)"
       % (bulk, math.pi / 2))
    must_fail("F10n", "acute lattice triangle taken for an empty hole (gives %.4f, an O(1/sqrt i) error)" % acute_only,
              lambda: require(abs(acute_only - math.pi / 2) < 0.01, "not Delaunay"))
    require(worst[1] == (1, 2, 4) and worst[0] > bulk + 0.25, "F11")
    require(all(run[4][1] == (1, 2, 4) and abs(run[4][0] - worst[0]) < 0.01 for run in runs), "F11 sizes")
    ok("FLOAT", "F11", "worst hole of the whole spiral is at the pole, points %s: density %.4f = %.3f x hexagonal, for N=501, 2001 and 20001 alike"
       % (worst[1], worst[0], worst[0] * math.sqrt(27) / (2 * math.pi)))


# =============================================================== H. engineering numbers
def section_H():
    out("\n== H. Engineering numbers (floating point; stresses are ASSUMED design inputs, not measurements) ==")
    pic = lambda nu: 2 / ((1 - nu) + math.sqrt(2 * (1 - nu) * (2 + nu)))
    out("  H1. Thin walls, parabolic stress, two-point datum, end stock d0; u = 10% stress error")
    out("      material      H     L    sig_sk   d0    kL/pi   Pi     naive   comp(u=10%)  peak cut  recuts to 1um")
    rows = (("Ti-6Al-4V", 114e3, .33, 2.0, 40., 200., .20), ("Ti-6Al-4V", 114e3, .33, 1.5, 60., 200., .20),
            ("IN718", 200e3, .29, 3.0, 60., 400., .30), ("IN718", 200e3, .29, 5.0, 60., 400., .30),
            ("Si3N4", 310e3, .27, 5.0, 30., 50., .10))
    for name, E, nu, H, L, s, d0 in rows:
        Ep = E / (1 - nu**2)
        k = math.sqrt(6 * s / (Ep * H * H))
        th = k * L / 2
        P = (2 * th / math.pi) ** 2
        naive = k * k * d0 * L * L / 8 * 1e3
        if P < 1:
            ke = th / math.sqrt(1.1)
            comp = "%8.2f um" % (0.1 * d0 * (1 / math.cos(ke) - 1) * 1e3)
            peak = "%.3f mm" % (d0 / math.cos(th))
            # exact error after n recuts at centre: tail of the sec series
            c = [1.0]
            for n in range(1, 60):
                c.append(-sum((-1) ** j / math.factorial(2 * j) * c[n - j] for j in range(1, n + 1)))
            tail = lambda n: d0 * 1e3 * (1 / math.cos(th) - sum(c[i] * th ** (2 * i) for i in range(n + 1)))
            nrec = next(n for n in range(60) if tail(n) < 1.0)
        else:
            comp, peak, nrec = "   none   ", "  none  ", "diverges"
        out("      %-10s %4.1f  %4.0f   %5.0f   %.2f   %.3f  %.3f  %6.1f um %s  %s  %s" % (name, H, L, s, d0, 2 * th / math.pi, P, naive, comp, peak, nrec))
    require(True, "table")
    out("  H2. Closed spherical shells, tensile skin stress, uniform cut 0.2h then worst harmonic")
    out("      material     R     h*    sig_s   Pi     Pi_crit  P=Pi/Pi_c  l*   uniform-mode miss  worst-mode miss per 50um  gain(u=10%)")
    for name, E, nu, R, h, s in (("Ti-6Al-4V", 114e3, .33, 100., 2.0, 300.), ("IN718", 200e3, .29, 150., 1.0, 500.),
                                 ("Ti-6Al-4V", 114e3, .33, 250., 1.0, 400.), ("Si3N4", 310e3, .27, 10., 2.0, 100.)):
        Pi, pc = s * R / (E * h), pic(nu)
        P = Pi / pc
        lam = 3 * (1 - nu**2) * pc * R / h
        l = (math.sqrt(1 + 4 * lam) - 1) / 2
        st = s / 1.2                                   # skin sigma_t so that relaxed surface stress sigma_t*H/h = s, H=1.2h
        miss = R * st * (1 - nu) / E * 0.2 * 1e3
        out("      %-10s %4.0f  %4.1f   %4.0f   %.4f   %.4f    %.4f   %4.1f   %8.2f um        %8.2f um               %s"
            % (name, R, h, s, Pi, pc, P, l, miss, 50 * P, "%.1fx" % ((1 - P) / .1) if P < 1 else "none: supercritical"))
    out("  H3. Critical geometry at a given relaxed surface stress")
    out("      material     sig_s    wall L/h (two-point)   wall L/h (best-fit)   sphere R/h")
    for name, E, nu, s in (("Ti-6Al-4V", 114e3, .33, 200.), ("Ti-6Al-4V", 114e3, .33, 500.), ("IN718", 200e3, .29, 400.),
                           ("IN718", 200e3, .29, 700.), ("Si3N4", 310e3, .27, 100.)):
        lh = math.pi * math.sqrt(E / (1 - nu**2) / (6 * s))
        out("      %-10s  %4.0f        %6.1f                 %6.1f              %6.0f" % (name, s, lh, 2 * lh, pic(nu) * E / s))
    out("  H4. Whole-sphere finishing, cusp 1 um: minimum connected path length")
    for rho, Rc in ((25., 3.), (25., 6.), (50., 6.)):
        e = 1e-3
        s2 = e * (2 * Rc - e) / (4 * (rho + Rc) * (rho + e))
        Lm = math.pi * rho * math.sqrt(1 / s2 - 1)
        phi = 2 * math.asin(math.sqrt(s2))
        n = math.ceil(math.pi / phi)
        out("      rho=%.0f Rc=%.0f mm: pitch %.4f mm, L_min = %.3f m; realisable n=%d path %.3f m (+%.3f%%)"
            % (rho, Rc, 2 * rho * phi, Lm / 1e3, n, math.pi * rho / math.tan(math.pi / (2 * n)) / 1e3,
               100 * (math.tan(phi / 2) / math.tan(math.pi / (2 * n)) - 1)))
    ok("FLOAT", "H", "tables above are evaluations of the verified formulas")


def section_Z():
    out("\n== Z. Hygiene ==")
    with open(os.path.abspath(__file__), "r", encoding="utf-8") as fh:
        tree = ast.parse(fh.read())
    require(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), "bare assert found")
    ok("EXACT", "Z1", "no assert statements in this file (AST scan), so -O removes no checks")
    must_fail("Z2", "require(False)", lambda: require(False, "sanity"))


def main():
    out("HASM equilibrium geometry verification")
    out("exact layer: fractions.Fraction, Q(sqrt5); symbolic layer: " + ("SymPy " + sp.__version__ if sp else "NOT RUN (SymPy missing)"))
    for sec in (section_A, section_B, section_C, section_D, section_E, section_F, section_H, section_Z):
        sec()
    out("\nchecks: %(EXACT)d exact, %(SYMPY)d symbolic, %(FLOAT)d float witnesses, %(NEGCTL)d negative controls" % COUNT)
    out("VERDICT: " + ("ALL PASS" if sp else "PARTIAL - exact layer passed, symbolic layer NOT RUN"))
    digest = hashlib.sha256("\n".join(LINES).encode()).hexdigest()
    print("output sha256: " + digest)
    return 0 if sp else 2


if __name__ == "__main__":
    try:
        code = main()
    except RuntimeError as exc:
        print(str(exc))
        code = 1
    sys.exit(code)
