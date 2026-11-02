"""Functional diff main -> TEST: unparse each top-level item without docstrings/annotations/comments and diff."""
import ast
import difflib
import sys
from pathlib import Path

CODE = Path(__file__).resolve().parent / "code"


def strip(tree):
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.ClassDef, ast.Module)):
            b = node.body
            if b and isinstance(b[0], ast.Expr) and isinstance(b[0].value, ast.Constant) and isinstance(b[0].value.value, str):
                node.body = b[1:] or [ast.Pass()]
        if isinstance(node, ast.FunctionDef):
            node.returns = None
            for a in node.args.args + node.args.kwonlyargs:
                a.annotation = None
    return tree


def items(path):
    t = strip(ast.parse(open(path).read()))
    d = {}
    for n in t.body:
        if isinstance(n, (ast.FunctionDef, ast.ClassDef)):
            d[n.name] = ast.unparse(n)
        else:
            d.setdefault("<toplevel>", []).append(ast.unparse(n))
    if "<toplevel>" in d:
        d["<toplevel>"] = "\n".join(d["<toplevel>"])
    return d


for f in sys.argv[1:]:
    a, b = items(CODE / "main" / "src" / ("%s.py" % f)), items(CODE / "TEST" / "src" / ("%s.py" % f))
    print("#" * 20, f)
    for k in sorted(set(a) | set(b)):
        if a.get(k) == b.get(k):
            continue
        print("=" * 10, k)
        for line in difflib.unified_diff((a.get(k) or "").splitlines(), (b.get(k) or "").splitlines(), "main", "TEST",
                                         n=1, lineterm=""):
            print(line)
