"""Apply one arithmetic fault per source location, in memory, to trusted code."""

import ast
from collections import Counter
from pathlib import Path
import sys
from types import ModuleType

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import certify

# Enumerate every binary arithmetic operator in these physical formulas.
# No line numbers or list of individual passing sites to maintain.
TARGETS = {
    "orbits": ("_dot", "_cross", "conic", "_verify_conic", "third_law",
               "_verify_third_law", "_budget", "hohmann", "_verify_hohmann",
               "triangular", "_verify_triangular"),
    "symplectic": ("_tidal", "_energy", "drift"),
    "lattice": ("advance", "truncate"),
}
SWAPS = {ast.Add: ast.Sub, ast.Sub: ast.Add, ast.Mult: ast.Add,
         ast.Div: ast.Mult, ast.FloorDiv: ast.Mod, ast.Pow: ast.Mult}


def mutants(tree, targets):
    for fn in tree.body:
        if not isinstance(fn, ast.FunctionDef):
            continue
        for node in ast.walk(fn):
            arithmetic = fn.name in targets and isinstance(node, ast.BinOp)
            scatter = fn.name == "impulses" and isinstance(node, ast.AugAssign)
            if not (arithmetic or scatter):
                continue
            site = f"{fn.name}@{node.lineno}:{node.col_offset} {ast.unparse(node)}"
            old = node.op
            node.op = SWAPS[type(old)]()
            yield site
            node.op = old


def load(tree, name):
    module = ModuleType(name)
    exec(compile(tree, name, "exec"), module.__dict__)
    return module


def evaluate(module, baseline, name):
    if name == "lattice":
        for model in module.MODELS:
            for n, steps in ((2, 3), (17, 129)):
                if module.record(model, n, steps) != baseline[model, n]:
                    return "mismatch"
    elif name == "symplectic":
        for row in baseline:
            if row["kind"] == "drift":
                module.verify(row)
            elif module._symplectic(row["method"], row["system"]) != row:
                return "mismatch"
    else:
        for expected, observed in zip(baseline, module.records(), strict=True):
            if expected != observed:
                return "mismatch"
            module.verify(expected)
    return "survived"


def main():
    with certify.CORPUS.open("rb") as stream:
        rows = [certify.decode(line) for line in stream]
    baseline = {
        "lattice": {(r["model"], r["n"]): r for r in rows if r["kind"] == "lattice"},
        "orbits": [r for r in rows if r["kind"] in ("conic", "third_law", "hohmann", "cr3bp")],
        "symplectic": [r for r in rows if r["kind"] == "drift" or r.get("system") == "kepler"],
    }
    outcomes = Counter()
    survivors = []
    for name, targets in TARGETS.items():
        path = ROOT / "src" / (name + ".py")
        tree = ast.parse(path.read_text(encoding="utf-8"))
        if evaluate(load(tree, name), baseline[name], name) != "survived":
            raise RuntimeError(f"{name} baseline failed")
        for site in mutants(tree, targets):
            module = load(tree, name)
            # Compilation and unexpected runtime failures must fail the suite.
            try:
                outcome = evaluate(module, baseline[name], name)
            except ValueError:
                outcome = "invariant"
            if outcome == "survived":
                survivors.append(site)
            outcomes[outcome] += 1
    if survivors or outcomes.total() < 100:
        raise RuntimeError(f"mutation coverage failure {outcomes}: {survivors}")
    print(f"Mutants killed {outcomes.total()}/{outcomes.total()} "
          f"(invariant={outcomes['invariant']} mismatch={outcomes['mismatch']})")


if __name__ == "__main__":
    main()
