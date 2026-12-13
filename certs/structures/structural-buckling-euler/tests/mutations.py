"""Run independent, single-edit source mutants against exact certificate streams."""
from collections import Counter
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from tempfile import TemporaryDirectory


SOURCE = Path(__file__).resolve().parents[1] / "src"

# Each pair replaces one unique expression in a fresh copy of the module.
BEAM = (
    # Hermite interpolation and integration
    ("-3/h**2, 2/h**3", "-3/h**2, 3/h**3"),
    ("-2/h, 1/h**2", "-1/h, 1/h**2"),
    ("3/h**2, -2/h**3", "3/h**2, 2/h**3"),
    ("-1/h, 1/h**2", "1/h, 1/h**2"),
    ("i * c for i, c", "c for i, c"),
    ("length**(i+j+1)", "length**(i+j)"),
    ("/ (i+j+1)", "/ (i+j+2)"),
    ("_diff(_diff(p))", "_diff(p)"),
    ("ei * c / h**3", "ei * c / h**2"),
    ("[12, 6*h, -12, 6*h]", "[12, 6*h, 12, 6*h]"),
    ("[6*h, 4*h*h,", "[6*h, 3*h*h,"),
    # Loads, constraints and assembly
    ("q*h/2, q*h*h/12", "q*h, q*h*h/12"),
    ("-q*h*h/12]", "q*h*h/12]"),
    ("g[2*e+i] += unit[i]", "g[2*e+i] = unit[i]"),
    ("+= local[i][j]", "+= 2*local[i][j]"),
    ('"cantilever": [0, 1]', '"cantilever": [0, 1, tip]'),
    ('"simply-supported": [0, tip]', '"simply-supported": [0, 1, tip]'),
    ('"fixed-fixed": [0, 1, tip, tip+1]', '"fixed-fixed": [0, 1, tip]'),
    ('"propped-cantilever": [0, 1, tip]', '"propped-cantilever": [0, 1]'),
    ("a - row[i] * b", "a + row[i] * b"),
    ("f[2*point_node] += p", "f[2*point_node+1] += p"),
    ("ku[i] - f[i] if", "ku[i] + f[i] if"),
    # End actions and exact recovery between nodes
    ("q*sum(lengths)", "q*lengths[0]"),
    ("+ sum(reactions[1::2])", "- sum(reactions[1::2])"),
    ("h*h, -2*h, 1", "h*h, -h, 1"),
    ("c + q * b / (24*ei)", "c - q * b / (24*ei)"),
    ("ei * c for c in _diff", "c / ei for c in _diff"),
    ("-c for c in _diff(m)", "c for c in _diff(m)"),
    ("-v[0], -m[0]", "v[0], -m[0]"),
    ("_at(v, h), _at(m, h)", "_at(v, h), _at(m, 0)"),
    ("flux[i+j] += value", "flux[i+j] = value"),
    ('_inner(part["w"], [1], h)', '_inner(part["w"][:4], [1], h)'),
    ("_inner(m, m, h) / (2*ei)", "_inner(m, m, h) / ei"),
    # Quadratic energy, reciprocity and obstructions
    ("_dot(u, ku) / 2", "_dot(u, ku)"),
    ("+ _dot([u[i] for i in free]", "- _dot([u[i] for i in free]"),
    ("response(f), response(g)", "response(f), response(f)"),
    ('_inner(m, unit["M"], h)', '_inner(m, m, h)'),
    ("q*q*sum(h**5", "q*q*sum(h**4"),
    ("(1440*ei)", "(720*ei)"),
    ('_dot(point["f"], uniform["u"])', '_dot(point["f"], point["u"])'),
    ('_dot(uniform["f"], point["u"])', '_dot(uniform["f"], uniform["u"])'),
    ("[1, 0]*3", "[0, 1]*3"),
    ("for a in (x, 1)", "for a in (x, 0)"),
    ("forged[0][1] += 1", "forged[0][1] += 0"),
)

BUCKLING = (
    # Slope products and geometric stiffness
    ("[0, -6, 6]", "[0, -6, 5]"),
    ("[h, -4*h, 3*h]", "[0, -4*h, 3*h]"),
    ("[0, 6, -6]", "[0, 6, 6]"),
    ("[0, -2*h, 3*h]", "[0, 2*h, 3*h]"),
    ("[b, 2*c]", "[b, c]"),
    ("Q(a*b, i+j+1)", "Q(a*b, i+j+2)"),
    ("ei / h**3", "ei / h**2"),
    ("gram(slopes, 1 / h)", "gram(slopes, h)"),
    ("30*h*x", "24*h*x"),
    ("36, 3*h, -36", "36, -3*h, -36"),
    ("4*h*h, -3*h, -h*h", "4*h*h, -3*h, h*h"),
    # Constraints, assembly, inertia and direction of negative energy
    ("fixed.add(1)", "fixed.update([1, 2*elements])"),
    ("matrix[offset+i][offset+j] += x", "matrix[offset+i][offset+j] = x"),
    ("pivots[k] * lower[j][k]", "lower[j][k]"),
    ("matrix[i][j] - sum", "matrix[i][j] + sum"),
    ("value / pivots[j]", "value * pivots[j]"),
    ("a-load*b", "a+load*b"),
    ("ldl(_pencil(k, g, lo))", "ldl(_pencil(k, g, hi))"),
    ("ldl(_pencil(k, g, hi))", "ldl(_pencil(k, g, lo))"),
    ("v[j] = Q(1)", "v[j] = Q(2)"),
    ("-sum(lower[r][i]*v[r]", "sum(lower[r][i]*v[r]"),
    ("_quadratic(k, v), _quadratic(g, v)", "_quadratic(g, v), _quadratic(k, v)"),
    # Determinants, interpolation and Sturm isolation
    ("pivot * matrix[j][k] -", "pivot * matrix[j][k] +"),
    ("previous = pivot", "previous = 1"),
    ("_pencil(a, b, -j)", "_pencil(a, b, j)"),
    ("(-1)**j * differences[0]", "differences[0]"),
    ("factorial(j)", "factorial(j+1)"),
    ("j*x+y", "j*x-y"),
    ("v-u for u, v", "u-v for u, v"),
    ("i*x for i, x", "x for i, x"),
    ("_primitive([-x for x in a])", "_primitive(a)"),
    ("total * value.numerator + coeff", "total * value.numerator - coeff"),
    ("sum(a != b for a, b", "sum(a == b for a, b"),
    # Continuum brackets and nominal factors
    ("Q(left, scale)", "Q(left+2, scale)"),
    ("Q(right+1, scale)", "Q(right-1, scale)"),
    ("factorial(2*m+3)", "factorial(2*m+2)"),
    ("factorial(2*m+1)", "factorial(2*m)"),
    ("2*(m+1)", "2*m"),
    ("upper[:-1]", "upper[:-3]"),
    ("prop = _continuum_root(True)", "prop = _continuum_root(False)"),
    ("y/4 for y", "y/2 for y"),
    ("Q(4), Q(1), Q(1, 2)", "Q(4), Q(1), Q(1, 3)"),
    ("Q(1, 2), Q(1, 4)", "Q(1, 2), Q(1, 16)"),
    ("factors[0] / x", "x / factors[0]"),
)

SHEAR = (
    # Thin-beam scaling, integration and incremental kinematics
    ("EI = Q(1, 3)", "EI = Q(1, 4)"),
    ("4 * EI", "3 * EI"),
    ("_positive(slenderness) ** 2", "_positive(slenderness)"),
    ("a = Q(1, n)", "a = Q(1, n+1)"),
    ("shear * a * a / 12", "shear * a / 12"),
    ("/ 12 if full", "/ 6 if full"),
    ("if full else 0", "if not full else 0"),
    ("couple + load", "couple - load"),
    ("i + Q(1, 2)", "i + 1"),
    ("theta + a * moment", "theta - a * moment"),
    ("load / shear +", "0 +"),
    # Shear strain, quadrature weights and nodal balance
    ("(theta + new_theta) / 2", "new_theta"),
    ("/ a - theta)", "/ a + theta)"),
    ("/ a - new_theta)", "/ a + new_theta)"),
    ("(left + right) / 2", "(left - right) / 2"),
    ("left = right = mean", "left = right = left"),
    ("(new_theta - theta) / a", "(new_theta + theta) / a"),
    ("(-mean, -m", "(mean, -m"),
    ("2 * left + right", "left + right"),
    ("left + 2 * right", "left + right"),
    ("forces[2 * i + j] += value", "forces[2 * i + j] = value"),
    ("-load - couple", "-load + couple"),
    # Compliance, mesh error and the two integration rules
    ("12 * n * n * EI", "12 * n * EI"),
    ("continuum = 1 + 1 / shear", "continuum = 1"),
    ("1 - Q(1, 4 * n * n)", "1 + Q(1, 4 * n * n)"),
    ("_tip(n, shear, True, 1, 0)", "_tip(n, shear, False, 1, 0)"),
    ("_tip(n, shear, False, 1, 0)", "_tip(n, shear, False, 0, 1)"),
    ("_tip(n, shear, True, 0, 1)", "_tip(n, shear, True, 1, 0)"),
    ("_tip(n, shear, False, 0, 1)", "_tip(n, shear, True, 0, 1)"),
    ("continuum / full !=", "full / continuum !="),
    ("3 * n * n)", "4 * n * n)"),
    ("reduced != thin +", "reduced != thin -"),
    ("x / (1 + excess)", "x * (1 + excess)"),
    # Rounded elimination and exact reference values
    ("exponent - 23", "exponent - 24"),
    ("round(x / step)", "(x // step)"),
    ("-a / 2, EI", "a / 2, EI"),
    ("EI + a / 4", "EI + a / 3"),
    ("a * c - b * b", "a * c + b * b"),
    ("exact = c / determinant", "exact = a / determinant"),
    ("(a - b) ** 2", "(a + b) ** 2"),
    ("rnd(bb / aa)", "rnd(aa / bb)"),
    ("cc - rnd(factor * bb)", "cc + rnd(factor * bb)"),
    ("rnd(-factor / dd)", "rnd(factor / dd)"),
    ("1 - rnd(bb * theta)", "1 + rnd(bb * theta)"),
)


def load_module(path):
    spec = spec_from_file_location(path.stem, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def classify(module, reference):
    i = 0
    try:
        for i, row in enumerate(module.records(), start=1):
            if i > len(reference) or row != reference[i-1]:
                return "changed"
    except ArithmeticError as error:
        # Only explicit failed identities qualify. Propagate numerical crashes.
        if type(error) is not ArithmeticError:
            raise
        return "invariant"
    return "survived" if i == len(reference) else "changed"


def run(name, edits, temp):
    path = SOURCE / (name + ".py")
    reference = list(load_module(path).records())
    source = path.read_text(encoding="utf-8")
    if not reference or len(edits) != 44 or len(set(edits)) != len(edits):
        raise ValueError(f"invalid case inventory for {name}")
    counts = Counter()
    for index, (old, new) in enumerate(edits):
        if old == new or source.count(old) != 1:
            raise ValueError(f"{name} needs a unique mutation site for {old!r}")
        copy = temp / f"{name}_{index}.py"
        copy.write_text(source.replace(old, new), encoding="utf-8")
        result = classify(load_module(copy), reference)
        if result == "survived":
            raise RuntimeError(f"{name} mutant survived replacing {old!r} with {new!r}")
        counts[result] += 1
    print(f"{name} killed={sum(counts.values())}/{len(edits)} "
          f"invariant={counts['invariant']} changed={counts['changed']}")
    return sum(counts.values())


def main():
    modules = (("beam", BEAM), ("buckling", BUCKLING), ("shear", SHEAR))
    with TemporaryDirectory() as directory:
        killed = sum(run(name, edits, Path(directory)) for name, edits in modules)
    print(f"source mutations killed={killed}/{sum(len(edits) for _, edits in modules)}")


if __name__ == "__main__":
    main()
