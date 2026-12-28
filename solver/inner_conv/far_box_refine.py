#!/usr/bin/env python3
"""far_box_refine.py: far_weighted_defect.py's `refine` at the e of the centre file instead of 1/98 (#89, proof/A_far_box.md 5.13)

    far_box_refine.py refine --fields=F.pkl --center=C.npz --out=NEW.npz [--steps=2 --Mc=73 --L=130 --N=96 --J=90]
    far_box_refine.py many --fields=F.pkl --in=DIR --out=DIR --ks=0:41 --xcache=X.npz [--steps=8 --tol=2e-17 --noverify=1 --Mc=73 --L=130 --N=96 --J=90]
                                                                   every node's c<k>.npz in DIR refined to r<k>.npz in OUT with one block inverse (made once, kept in X.npz)
    far_box_refine.py check --center=C.npz [--mutate=nofix|noefix]   the centre's e is the file's float64 and its e1 = e/(1 - e), and far_weighted_block is installed at that e; exit 1 when not

far_weighted_cert.Center reads e = 1/(D - 2) with D = 100. This file replaces that class by one that reads the file's e (a float64, taken exactly) and runs the refinement of
far_weighted_defect.py unchanged, with far_weighted_block installed at the e of the first centre (far_box_efix.py: the block's Fields write e = 1/98 as a literal; --efix=0 keeps it, for an inverse at 1/98).
F.pkl is an enclosure at that e whose block inverts the step's derivative; one node per run then, and an --xcache made at another e is refused. With --efix=0 the inverse is at 1/98 and the
Newton step converges linearly with the ratio |1 - X'A(e)|, and `--steps` must allow for it. Run from solver/inner_conv."""
import os
import sys
from fractions import Fraction

import numpy as np
from flint import arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--")); POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate"); _argv = sys.argv; sys.argv = sys.argv[:1]
EFIX = None
if KW.get("efix", "1") == "1" and MUTATE != "noefix" and POS and POS[0] in ("many", "refine", "check") and ("center" in KW or "in" in KW):
    import far_box_efix as ef
    EFIX = Fraction(float(np.load(KW["center"] if "center" in KW else os.path.join(KW["in"], f"c{KW.get('ks', '0:41').split(':')[0]}.npz"))["e"])); ef.install(EFIX)
import far_weighted_cert as fc  # noqa: E402
import far_weighted_defect as fd  # noqa: E402
sys.argv = _argv


class CenterE(fc.Center):
    def __init__(s, path, N, L, D=100):
        super().__init__(path, N, L, D)
        if MUTATE != "nofix":
            from fractions import Fraction
            ctx.prec = 200
            q = Fraction(float(np.load(path)["e"])); s.e = arb(q.numerator) / q.denominator; s.e1 = s.e / (1 - s.e)


class CachedBlock(fd.Block):
    """fd.Block with its inverse kept in a file: the section and the inverse of the block take most of a refinement's time and do not depend on the node"""
    def __init__(s, fl, J, M, M2, Lm, N1):
        path = KW["xcache"]; want = EFIX if EFIX is not None else Fraction(1, 98)
        if os.path.exists(path):
            z = np.load(path); s.J, s.M, s.jr, s.mr, s.X, s.err = int(z["J"]), int(z["M"]), z["jr"], z["mr"], z["X"], float(z["err"])
            assert (s.J, s.M) == (J, M), f"{path} holds J {s.J} M {s.M}, asked J {J} M {M}"
            got = Fraction(str(z["e"])) if "e" in z else Fraction(1, 98)
            assert got == want, f"{path} holds the inverse at e {float(got)!r}, this run's block is at e {float(want)!r}"
        else:
            super().__init__(fl, J, M, M2, Lm, N1); np.savez(path, J=s.J, M=s.M, jr=s.jr, mr=s.mr, X=s.X, err=s.err, e=str(want))


def many():
    fl = fd.fb.load_fields(KW["fields"]); J, L, N, Mc = fd.opt("J", 90), fd.opt("L", 130), fd.opt("N", 96), fd.opt("Mc", 73); lo, hi = (int(v) for v in KW.get("ks", "0:41").split(":"))
    full = CachedBlock(fl, J, Mc, Mc + 2, L, N - 2); fd.say(f"full block ready, error {full.err:.1e}"); steps, tol = fd.opt("steps", 8), float(KW.get("tol", 2e-17)); os.makedirs(KW["out"], exist_ok=True)
    for k in range(lo, hi):
        z = dict(np.load(os.path.join(KW["in"], f"c{k}.npz")))
        if EFIX is not None and Fraction(float(z["e"])) != EFIX: raise SystemExit(f"node {k}'s e {float(z['e'])!r} is not the block's {float(EFIX)!r}: one block per node, or --efix=0 for the inverse at 1/98")
        out = os.path.join(KW["out"], f"r{k}.npz"); last = None
        for it in range(steps + 1):
            np.savez(out, **z); ct, res = fd.center_fields(out, N, L); F = fd.residual(res, ct.omega, ct.e); o = full.norms(F, 90.0); v = float(np.hypot(o["Y"], o["omega"]))
            fd.say(f"node {k} step {it}: ||F|| {o['F']:.4e}, |X'PF| {v:.4e} (Y {o['Y']:.3e}, omega {o['omega']:.3e})")
            if v < tol or (last is not None and v > 0.9 * last): break
            last = v
            if it < steps: z = fd.moved(z, full, full.solve(F))
            if it < steps and KW.get("noverify") == "1": np.savez(out, **z); v = float("nan"); fd.say(f"node {k} moved once, not evaluated again"); break
        fd.say(f"node {k} saved {out}, |X'PF| {v:.4e}")
    return 0


def check():
    import os, tempfile
    d = tempfile.mkdtemp(); p = os.path.join(d, "c.npz"); z = dict(np.load(KW["center"])); z["e"] = np.float64(1 / 173); np.savez(p, **z)
    ctx.prec = 200; ct = CenterE(p, 4, 4); bad = []
    def ok(name, c, v=""):
        print(("ok   " if c else "FAIL ") + name, v, flush=True)
        if not c: bad.append(name)
    ok("e is the file's double, exactly", abs(float((ct.e - arb(float(1 / 173))).abs_upper())) < 1e-60, ct.e)
    ok("e1 = e/(1 - e)", abs(float((ct.e1 - ct.e / (1 - ct.e)).abs_upper())) < 1e-60)
    ok("e is not 1/98", abs(float(ct.e) - 1 / 98) > 1e-3)
    fb = sys.modules["far_weighted_block"]; ok("far_weighted_block carries the centre file's e", getattr(fb, "EFIX", (None,))[0] == str(Fraction(float(np.load(KW["center"])["e"]))), getattr(fb, "EFIX", None) and fb.EFIX[0])
    print("exit", 1 if bad else 0); return 1 if bad else 0


if __name__ == "__main__":
    cmd = POS[0] if POS else "check"; fc.Center = CenterE; fd.KW.update({k: v for k, v in KW.items()})
    sys.exit(check() if cmd == "check" else many() if cmd == "many" else fd.refine())
