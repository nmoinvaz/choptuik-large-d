#!/usr/bin/env python3
"""far_box_efix.py: far_weighted_block.py at another e than 1/98 (#89, proof/A_far_box.md 5.10)

far_weighted_block.py writes e = 1/98 and e1 = 1/97 as literals in four places (Fields, Young's alpha_sup, near_op, y0_cert). install(e) reads that file, replaces each literal by a
function of e, checks the number of replacements, and registers the result as the module far_weighted_block, so that every later import gets it. The file on disk is not changed.

    far_box_efix.py check [--mutate=skip]      the helpers carry e, no literal is left, a fifth literal is refused; exit 1 when a check fails
"""
import hashlib
import os
import sys
import types
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "far_weighted_block.py")
LITERALS = (("arb(1) / 98", "_E()", 4), ("arb(1) / 97", "_E1()", 1))


def patched_source(e):
    """the source of far_weighted_block.py with e = n / d; (text, sha256 of the original file)"""
    e = Fraction(e); raw = open(SRC, "rb").read(); text = raw.decode()
    for old, new, count in LITERALS:
        assert text.count(old) == count, f"far_weighted_block.py: {text.count(old)} copies of {old!r}, expected {count}"
        text = text.replace(old, new)
    helpers = (f"\n_EN, _ED = {e.numerator}, {e.denominator}\n\n\ndef _E():\n    return arb(_EN) / _ED\n\n\ndef _E1():\n    return arb(_EN) / (_ED - _EN)\n")
    marker = "from flint import acb, acb_mat, arb, arb_mat, ctx  # noqa: E402\n"
    assert text.count(marker) == 1
    return text.replace(marker, marker + helpers), hashlib.sha256(raw).hexdigest()


def install(e):
    """register far_weighted_block at e as sys.modules['far_weighted_block']; returns the module"""
    text, sha = patched_source(e)
    mod = types.ModuleType("far_weighted_block"); mod.__file__ = SRC; mod.EFIX = (str(Fraction(e)), sha)
    sys.modules["far_weighted_block"] = mod; sys.path.insert(0, HERE)
    exec(compile(text, SRC, "exec"), mod.__dict__)
    return mod


def check():
    bad = []
    def ok(name, c, v=""):
        print(("ok   " if c else "FAIL ") + name, v, flush=True)
        if not c: bad.append(name)
    t98, sha = patched_source(Fraction(1, 98)); t173, _ = patched_source(Fraction(1, 173))
    ok("e = 1/98: the helpers hold 1 / 98", "_EN, _ED = 1, 98" in t98)
    ok("e = 1/173: the helpers hold 1 / 173", "_EN, _ED = 1, 173" in t173)
    if "--mutate=skip" in sys.argv: t98 = t98.replace("_E()", "arb(1) / 98", 1)
    ok("no literal 98 or 97 of e is left", "arb(1) / 98" not in t98 and "arb(1) / 97" not in t98)
    global SRC; text = open(SRC).read().replace("arb(1) / 98", "arb(1) / 98; e2 = arb(1) / 98", 1)
    import tempfile
    tmp = tempfile.NamedTemporaryFile("w", suffix=".py", delete=False); tmp.write(text); tmp.close(); old, SRC = SRC, tmp.name
    try: patched_source(Fraction(1, 98)); ok("a fifth literal of 1/98 is refused", False)
    except AssertionError as ex: ok("a fifth literal of 1/98 is refused", True, str(ex)[:70])
    SRC = old
    print("exit", 1 if bad else 0); return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(check())
