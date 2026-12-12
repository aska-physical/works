"""Replace a single arithmetic operator in each selected constitutive or update formula."""

import ast
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from elasticerts import elasticity, grid, waves
from elasticerts.native import Native
from elasticerts.records import CORPUS, cases, encode, replay, verify


# Each site has one alternative. We only mutate numeric expressions, leaving
# indexing, iteration bounds and polynomial long-division control flow intact.
SWAP = {ast.Add: ast.Sub, ast.Sub: ast.Add, ast.Mult: ast.Add, ast.Div: ast.Mult,
        ast.Pow: ast.Mult, ast.FloorDiv: ast.Mult}
TARGETS = {
    elasticity: ("_dot", "isotropic", "hexagonal", "stiffness", "speed_ratio",
                 "christoffel", "_cross", "acoustic"),
    waves: ("_evaluate", "rayleigh", "_norm", "_divide", "_propagate", "scattering"),
    grid: ("courant2", "rollout"),
}


def sites(tree, targets):
    for fn in tree.body:
        if not isinstance(fn, ast.FunctionDef) or fn.name not in targets:
            continue
        if fn.name == "rollout":
            expressions = [node.value for node in ast.walk(fn)
                           if isinstance(node, ast.AugAssign) or
                           (isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
                            and node.targets[0].id in ("k", "dx", "dy", "shear"))]
        else:
            expressions = [fn]
        for expr in expressions:
            indices = {part for node in ast.walk(expr) if isinstance(node, ast.Subscript)
                       for part in ast.walk(node.slice)}
            for node in ast.walk(expr):
                if isinstance(node, ast.BinOp) and type(node.op) in SWAP and node not in indices:
                    yield fn.name, node


def observations(module, api):
    # Exercise both sides of the volumetric stability threshold.
    if module is elasticity:
        yield encode(api["stiffness"]("isotropic", (-3, 5)))
    if module is grid:
        try:
            api["courant2"](1, -2, 3)
        except ValueError:
            yield "rejected"
        else:
            yield "accepted"
    for kind, args in cases():
        if module is elasticity and kind == "elastic":
            family, params, n, rho = args
            material = api["stiffness"](family, params)
            yield encode((material, api["acoustic"](material["matrix"], n, rho)))
        elif module is elasticity and kind == "rayleigh":
            yield encode(api["speed_ratio"](*args))
        elif module is waves and kind == "rayleigh":
            yield encode(api["rayleigh"](*args))
        elif module is waves and kind == "scattering":
            yield encode(api["scattering"](*args))
        elif module is grid and kind == "grid":
            nx, ny, steps, a, b, c, seed = args
            yield encode((api["courant2"](a,b,c),
                          api["rollout"](grid.pattern(nx,ny,seed), nx, ny, steps, a,b,c)))


def main():
    with CORPUS.open("rb") as stream:
        verify(stream, replay(Native()))
    killed = Counter()
    survivors = []
    for module, targets in TARGETS.items():
        baseline = list(observations(module, vars(module)))
        path = Path(module.__file__)
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for fn, node in sites(tree, targets):
            original = node.op
            node.op = SWAP[type(original)]()
            namespace = {"__name__": module.__name__}
            exec(compile(tree, path.name, "exec"), namespace)
            node.op = original
            try:
                changed = any(a != b for a, b in zip(observations(module, namespace),
                                                     baseline, strict=True))
            except (ArithmeticError, ValueError):
                changed = True
            if changed:
                killed[path.stem] += 1
            else:
                survivors.append((fn, node.lineno, ast.unparse(node)))
    total = killed.total() + len(survivors)
    print(f"mutants killed {killed.total()}/{total}", dict(killed))
    if survivors or total < 100:
        raise SystemExit(f"insufficient mutation coverage, survivors {survivors}")


if __name__ == "__main__":
    main()
