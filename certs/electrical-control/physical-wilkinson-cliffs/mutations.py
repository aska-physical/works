"""In-memory mathematical mutants. Only the trusted adjacent source files are used."""
from pathlib import Path
import ast
import runpy

HERE = Path(__file__).resolve().parent
EDITS = {
    "operators": [
        ("round(x/g)*g", "int(x/g)*g"),
        ("g /= 2", "g /= 4"),
        ("k % 2 == 1", "k % 2 == 0"),
        ("pivot*b[j][k] -", "pivot*b[j][k] +"),
        ("a[i][l] -=", "a[i][l] +="),
        ("c+b*b/a", "c-b*b/a"),
        ("c+cut(", "c-cut("),
        ("a*d-b*c", "a*d+b*c"),
        ("1+det+a+d", "2+det+a+d"),
        ("1-det,", "2-det,"),
        ("s-d*t", "s+d*t"),
        ("h*h*k/4", "h*h*k/2"),
        ("d*k*h**3/6", "d*k*h**3/3"),
        ("(d*d-k)*h**3", "(d*d+k)*h**3"),
        ("b*c-a*d", "b*c+a*d"),
        ("1/x, endpoint", "x, endpoint"),
        ("y[i][j]+w", "y[i][j]-w"),
    ],
    "reference": [
        ("2*r+(k & 1)", "2*r+1"),
        ("Q(determinant(g), z*a)", "Q(determinant(g), z*a*2)"),
        ("last, tie = 1/x, 0", "last, tie = 1/x, 1"),
    ],
    "panel": [
        ("5*m)/(2*m-b)", "5*m)/(2*m+b)"),
        ("adjacent(z, 1, p)", "adjacent(z, -1, p)"),
    ],
}


def edits(name, source):
    for old, new in EDITS.get(name, []):
        if source.count(old) != 1:
            raise ValueError(old)
        yield "equation", old, source.replace(old, new)
    tree = ast.parse(source)
    for node in ast.walk(tree):
        if isinstance(node, ast.BoolOp):
            original = node.op
            node.op = ast.Or() if isinstance(original, ast.And) else ast.And()
            yield "boolean", str(node.lineno), ast.unparse(tree)
            node.op = original


def main():
    cases = runpy.run_path(str(HERE/"controls.py"))["cases"]
    counts = {"equation": 0, "boolean": 0}
    for name in ("operators", "reference", "panel", "verify"):
        source = (HERE/(name+".py")).read_text(encoding="utf-8")
        cases({name: ast.unparse(ast.parse(source))})
        for kind, label, body in edits(name, source):
            try:
                cases({name: body})
            except (AssertionError, ArithmeticError, FileNotFoundError):
                counts[kind] += 1
            else:
                raise ValueError(f"survived {name} {kind} {label}")
    print("mutations rejected", counts)


if __name__ == "__main__":
    main()
