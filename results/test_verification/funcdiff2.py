"""Functional diff of top-level items (docstrings/annotations/comments ignored).

    python funcdiff2.py <fileA> <fileB>
"""
import ast
import difflib
import sys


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
    t = strip(ast.parse(open(path).read().replace("\r\n", "\n")))
    d = {}
    for n in t.body:
        if isinstance(n, (ast.FunctionDef, ast.ClassDef)):
            d[n.name] = ast.unparse(n)
        else:
            d.setdefault("<toplevel>", []).append(ast.unparse(n))
    if "<toplevel>" in d:
        d["<toplevel>"] = "\n".join(d["<toplevel>"])
    return d


a, b = items(sys.argv[1]), items(sys.argv[2])
for k in sorted(set(a) | set(b)):
    if a.get(k) == b.get(k):
        continue
    print("=" * 10, k)
    for line in difflib.unified_diff((a.get(k) or "").splitlines(), (b.get(k) or "").splitlines(), "A", "B", n=1,
                                     lineterm=""):
        print(line)
