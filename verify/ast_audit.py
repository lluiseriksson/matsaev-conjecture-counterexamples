#!/usr/bin/env python3
"""AST audit: counts (float literals + float() calls, true-division operators, power operators)."""
import ast, sys
def audit(path):
    with open(path) as fh:
        tree = ast.parse(fh.read())
    fl = dv = pw = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float): fl += 1
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float": fl += 1
        if isinstance(node, (ast.BinOp, ast.AugAssign)) and isinstance(node.op, ast.Div): dv += 1
        if isinstance(node, (ast.BinOp, ast.AugAssign)) and isinstance(node.op, ast.Pow): pw += 1
    return fl, dv, pw
if __name__ == "__main__":
    bad = False
    for p in sys.argv[1:]:
        r = audit(p); print(p, r); bad |= r != (0, 0, 0)
    sys.exit(1 if bad else 0)
