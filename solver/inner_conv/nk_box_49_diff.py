#!/usr/bin/env python3
"""nk_box_49_diff.py: the later nk_box_second.py differs from the one that made the records only where it handles an
interval or a centre of zero width (review of #361).

    nk_box_49_diff.py OLD.py NEW.py [--mutate=const|guard]

Parses both files.  In NEW it (1) replaces every conditional expression `X if s.h else Y` by X, (2) deletes the block
`if not wide: ...` of shift_to, (3) reads `0 <= cen["amin"] <= cen["bmax"]` as `0 <= cen["amin"] < cen["bmax"]`.  These
are the values those lines have when s.h != 0 (an interval of positive width) and bmax > amin (a centre of positive
width).  The result must equal OLD as a syntax tree, docstrings and comments aside.  Exit 0 if equal, else 1, and prints
the first node that differs.  --mutate=const changes a number of NEW and --mutate=guard changes a guard to `s.k`;
each must exit 1.  Standard library only."""
import ast
import sys


class Strip(ast.NodeTransformer):
    def __init__(s, guard="h"):
        s.guard = guard; s.hits = {"ifexp": 0, "ifnot_wide": 0, "cmp": 0}

    def visit_IfExp(s, n):
        s.generic_visit(n)
        t = n.test
        if isinstance(t, ast.Attribute) and isinstance(t.value, ast.Name) and t.value.id == "s" and t.attr == s.guard:
            s.hits["ifexp"] += 1
            return n.body
        return n

    def visit_If(s, n):
        s.generic_visit(n)
        t = n.test
        if isinstance(t, ast.UnaryOp) and isinstance(t.op, ast.Not) and isinstance(t.operand, ast.Name) and t.operand.id == "wide" and not n.orelse:
            s.hits["ifnot_wide"] += 1
            return None
        return n

    def visit_Compare(s, n):
        s.generic_visit(n)
        if len(n.ops) == 2 and isinstance(n.ops[0], ast.LtE) and isinstance(n.ops[1], ast.LtE) and ast.unparse(n.comparators[0]) == "cen['amin']":
            s.hits["cmp"] += 1
            n.ops[1] = ast.Lt()
        return n


def tree(path, strip=None, mutate=None):
    t = ast.parse(open(path).read())
    if strip:
        t = strip.visit(t)
        ast.fix_missing_locations(t)
    if mutate == "const":
        for n in ast.walk(t):
            if isinstance(n, ast.Constant) and n.value == 1e-12: n.value = 1e-11; break
    return t


def main():
    if len(sys.argv) < 3: raise SystemExit(__doc__)
    old, new = sys.argv[1], sys.argv[2]
    mut = sys.argv[3].split("=")[1] if len(sys.argv) > 3 else None
    st = Strip("k" if mut == "guard" else "h")
    a = tree(old)
    b = tree(new, st, mut)
    print("replacements in NEW:", st.hits)
    if st.hits != {"ifexp": 2, "ifnot_wide": 1, "cmp": 1}:
        print("FAIL: not the 2 + 1 + 1 replacements expected"); return 1
    def strip_doc(t):
        for n in ast.walk(t):
            if isinstance(n, (ast.FunctionDef, ast.ClassDef, ast.Module)) and n.body and isinstance(n.body[0], ast.Expr) \
               and isinstance(n.body[0].value, ast.Constant) and isinstance(n.body[0].value.value, str):
                n.body[0].value.value = ""
        return t
    da, db = ast.dump(strip_doc(a)), ast.dump(strip_doc(b))
    if da == db:
        print("EQUAL: NEW with its zero-width branches taken out is OLD, as a syntax tree"); return 0
    i = next((k for k, (x, y) in enumerate(zip(da, db)) if x != y), min(len(da), len(db)))
    print("FAIL: differs near", da[max(0, i - 80):i + 80], "|||", db[max(0, i - 80):i + 80]); return 1


if __name__ == "__main__":
    sys.exit(main())
