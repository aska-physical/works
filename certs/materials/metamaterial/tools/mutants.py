"""Single-site replacements. Each tuple specifies a test, then Python and C edits.

The 'valid' probe requires a rejection on a valid stream. Other probes require
acceptance of a specific invalid stream, demonstrating a weakened check.
"""

PAIRS = (
    ("valid", ("bloch", "any(det[1:])", "any(det[0:])"),
     ("bloch", "qi(s == 0)", "qi(s != 0)")),
    ("valid", ("bloch", "delta**2 - 4", "delta**2 + 4"),
     ("bloch", "disc = sub(mul(tr, tr), four)", "disc = add(mul(tr, tr), four)")),
    ("valid", ("bloch", "(disc > 0) - (disc < 0)", "(disc >= 0) - (disc < 0)"),
     ("bloch", "emit_int(region)", "emit_int(region ? region : 1)")),
    ("valid", ("bloch", "delta*u - prev", "delta*u + prev"),
     ("bloch", "sub(mul(tr, u), prev)", "add(mul(tr, u), prev)")),
    ("valid", ("bloch", "norm < bound", "norm <= bound"),
     ("bloch", "cmp(norm, bound) >= 0", "cmp(norm, bound) > 0")),
    ("valid", ("bloch", "0 < lo <= hi", "0 < lo < hi"),
     ("bloch", "cmp(x, y) <= 0", "cmp(x, y) < 0")),
    ("valid", ("ssh", "parity == 0", "parity < 0"),
     ("ssh", "eq(v, w) ? -1", "!eq(v, w) ? -1")),
    ("valid", ("ssh", "(a, b) != (n, n - 1)", "(a, b) != (n, n)"),
     ("ssh", 'b == n - 1, "SSH inner energy"', 'b == n, "SSH inner energy"')),
    ("valid", ("ssh", "any(error) != (n > 1)", "any(error) != (n >= 1)"),
     ("ssh", "nonzero == (n > 1)", "nonzero == (n >= 1)")),
    ("valid", ("ssh", "wr > vr > 0", "wr < vr > 0"),
     ("ssh", "cmp(wr, vr) > 0", "cmp(wr, vr) < 0")),
    ("valid", ("frames", "or n0 - ns != dof - e", "or n0 + ns != dof - e"),
     ("frames", "&& n0-ns==f.dim", "&& n0+ns==f.dim")),
    ("valid", ("frames", "x + y == 0 for x, y in zip(rows[i]", "x - y == 0 for x, y in zip(rows[i]"),
     ("frames", "neg(r->a[i+3][k])", "r->a[i+3][k]")),
    ("valid", ("frames", "-2*(x+z), 2*h", "-2*(x+z), -2*h"),
     ("frames", "sub(d,g),sub(e,h)", "sub(e,h),sub(d,g)")),
    ("valid", ("elastic", "volume > 0 and shear > 0", "volume >= 0 and shear > 0"),
     ("elastic", "cmp(nu, q(1, d-1)) < 0", "cmp(nu, q(1, d-1)) <= 0")),
    ("valid", ("elastic", "bounds[1] <= trial <= bounds[2]", "bounds[1] < trial <= bounds[2]"),
     ("elastic", "cmp(x, limits[1]) >= 0", "cmp(x, limits[1]) > 0")),
    ("valid", ("elastic", "nu = -s12 / s11", "nu = s12 / s11"),
     ("elastic", "Q nu = neg(divq(b, a));", "Q nu = divq(b, a);")),
    ("valid", ("elastic", "9*k + 8*g", "9*k + 7*g"),
     ("elastic", "mul(qi(9), k), mul(qi(8), g)", "mul(qi(9), k), mul(qi(7), g)")),
    ("negative zero", ("verify", "str(value) != text or ", ""),
     ("verify", "!minus || a != 0", "!minus || a >= 0")),
    ("duplicate", ("verify", "key <= previous", "key < previous"),
     ("verify", "strcmp(previous, line) < 0", "strcmp(previous, line) <= 0")),
    ("trailer", ("verify", "if stream.read(1):", "if False:"),
     ("verify", "fgetc(in) == EOF && ", "")),
    ("padding", ("bloch", " or any(potentials[int(count):])", ""),
     ("bloch", "else require(v.n == 0,", "else require(true,")),
)

# Builtin overflow intrinsics have defined behavior even if the flag is ignored.
# Test these edits in the isolated arithmetic probe, without further computation.
ARITHMETIC = (
    ("sum", '!overflow && r >= -IMAX, "integer addition', 'overflow || r >= -IMAX, "integer addition'),
    ("product", '!overflow && r >= -IMAX, "integer multiplication',
     'overflow || r >= -IMAX, "integer multiplication'),
    ("min", '!overflow && r >= -IMAX, "integer addition', '!overflow, "integer addition'),
    ("minmul", '!overflow && r >= -IMAX, "integer multiplication',
     '!overflow, "integer multiplication'),
)
