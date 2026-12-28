#!/usr/bin/env python3
"""far_box_record.py: the one record the box proof writes and the join and the cone read (#89, proof/A_far_box.md 5.12)

    far_box_record.py make --plan=PLAN.json --merge=MERGE.json --close=CLOSE.json --poly=POLY.json --out=RECORD.json
    far_box_record.py show RECORD.json [--poly=POLY.json]
    far_box_record.py check [--mutate=nohash|noconst|norad|nodefects]    planted records; exit 1 when a check fails

The record holds the sha256 of the box's center file, the e-box, rho (the block's, 1/25) and rho_l1 (the center polynomial's, 41/1024), J, M, J0, lambda, Z, C, R and r, with the
constants of the box and the hashes of the plan and of the nodes' centers. far_box_job.py merge writes it from the merged nodes (the plan's fixed parameters, the largest certified
constants) and CLOSE.json (one record of far_box_close.py box: the closing test's constants and its test dict); make refuses a closing that used a constant below a node's.
The closing's R_NODE and R_REST must come from far_box_defect.py's merged bounds (CLOSE.json carries the sha256 of that file, which goes in the record): a closing that ran on far_box_plan's
D 100 values (R_unmeasured) is refused. Z, C, R and r are moved up one double. `load` re-checks the closing test in balls from the stored numbers and refuses a center file with another hash. Python-flint balls, no 80-bit type."""
import hashlib
import json
import math
import os
import sys
from fractions import Fraction

from flint import arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
KIND = "far_box_record"
RHO, RHO_L1 = "1/25", "41/1024"
FIELDS = ("kind", "poly_sha256", "e_box", "rho", "rho_l1", "J", "M", "J0", "lam", "Z", "C", "R", "r", "margin", "constants", "plan_sha256", "node_centers", "defects_sha256", "code")
CLOSE_OF = (("a", "a"), ("a_dag", "adag"), ("bN", "bN"), ("c", "c"), ("dN", "dN"))


class Refused(Exception):
    pass


def sha(path):
    return hashlib.sha256(open(os.path.expanduser(path), "rb").read()).hexdigest()


def up(x):
    return math.nextafter(float(x), math.inf)


def make(plan, merged, close, poly_path):
    """the record (a dict) of a merge's largest constants and a closing run. Refuses a closing that is not the merge's"""
    if not plan.get("box"): raise Refused("the plan names no e-box")
    for k, v in (("rho", RHO),):
        if str(plan["fixed"][k]) != v: raise Refused(f"the plan's {k} is {plan['fixed'][k]}, the record's is {v}")
    t = close.get("test")
    if not t or not t.get("ok") or close.get("closes") is False: raise Refused("the closing run does not close")
    if MUTATE != "nodefects" and (close.get("R_unmeasured") is not False or len(str(close.get("defects_sha256"))) != 64):
        raise Refused("the closing's R_NODE and R_REST are not from far_box_defect.py's bounds of the nodes' centres (R_unmeasured, no defects_sha256)")
    for q, k in CLOSE_OF:
        if MUTATE != "noconst" and not close[k] >= merged["largest"][q]: raise Refused(f"the closing used {k} {close[k]!r}, below the merged nodes' {q} {merged['largest'][q]!r}")
    rec = dict(kind=KIND, poly_sha256=sha(poly_path) if MUTATE != "nohash" else "0" * 64, e_box=[str(Fraction(v)) for v in plan["box"]], rho=RHO, rho_l1=RHO_L1,
               J=int(plan["fixed"]["J"]), M=int(plan["fixed"]["M"]), J0=int(plan["fixed"]["J0"]), lam=float(t["lam"]),
               Z=up(t["Z"]), C=up(t["C"]), R=up(t["R"]), r=up(t["radius"]) if MUTATE != "norad" else float(t["radius"]) / 2, margin=float(t["margin"]),
               constants=dict(merged["largest"], d2=close["d2"], dH=close["dH"], bQ=close["bQ"], kz2=close["kz2"]),
               plan_sha256=hashlib.sha256(json.dumps(plan, sort_keys=True).encode()).hexdigest(), node_centers=dict(plan["centers"]), defects_sha256=close.get("defects_sha256"),
               code=dict(record=hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()))
    verify(rec); return rec


def verify(rec):
    """the stored numbers close in balls: Z < 1, (1 - Z)^2 > 2 C R, r >= 2 R / (1 - Z); refuses a record that lacks a field"""
    ctx.prec = 200
    if rec.get("kind") != KIND: raise Refused(f"not a {KIND}: kind {rec.get('kind')!r}")
    for f in FIELDS:
        if f not in rec: raise Refused(f"the record has no field {f!r}")
    if rec["rho"] != RHO or rec["rho_l1"] != RHO_L1: raise Refused(f"rho {rec['rho']}, rho_l1 {rec['rho_l1']}: not {RHO}, {RHO_L1}")
    if len(str(rec["poly_sha256"])) != 64: raise Refused("poly_sha256 is not a sha256")
    Z, C, R, r = (arb(float(rec[k])) for k in ("Z", "C", "R", "r"))
    if not (arb(0) < Z < 1): raise Refused(f"Z {rec['Z']!r} is not in (0, 1)")
    if not (R > 0 and C > 0 and r > 0 and rec["lam"] > 0): raise Refused("R, C, r and lambda must be positive")
    if not ((1 - Z) ** 2 > 2 * C * R): raise Refused(f"the closing test fails on the stored numbers: (1 - Z)^2 {float((1 - Z) ** 2):.6g} <= 2 C R {float(2 * C * R):.6g}")
    if not (r >= 2 * R / (1 - Z)): raise Refused(f"r {rec['r']!r} is below 2 R / (1 - Z) = {float(2 * R / (1 - Z)):.17g}")
    a, b = (Fraction(v) for v in rec["e_box"])
    if not (0 < a < b): raise Refused(f"e-box {rec['e_box']} is not 0 < A < B")
    return rec


def load(path, poly=None):
    """the verified record; with poly, that file's sha256 must be the record's"""
    rec = json.load(open(os.path.expanduser(path))); verify(rec)
    if poly is not None and sha(poly) != rec["poly_sha256"]: raise Refused(f"the center file {os.path.basename(poly)} (sha256 {sha(poly)[:16]}) is not the box proof's ({rec['poly_sha256'][:16]})")
    return rec


def show(rec):
    return (f"box [{rec['e_box'][0]}, {rec['e_box'][1]}]: J {rec['J']}, M {rec['M']}, J0 {rec['J0']}, lambda {rec['lam']:.6f}, Z {rec['Z']:.6f}, C {rec['C']:.4e}, R {rec['R']:.4e}, "
            f"r {rec['r']:.4e}, margin {rec['margin']:.3f}, center sha256 {rec['poly_sha256'][:16]}")


def _planted():
    plan = dict(nodes=["n0", "n1"], e={"n0": "1/98", "n1": "1/173"}, centers={"n0": "a" * 64, "n1": "b" * 64}, box=["1/173", "1/98"], fixed=dict(rho=RHO, J=90, M=37, M2=158, Lm=216, N1=140, J0=90))
    merged = dict(largest=dict(a=0.05, a_dag=9.0e7, bN=0.54, c=0.07, dN=0.34))
    close = dict(a=0.051, adag=9.1e7, bN=0.55, c=0.071, dN=0.34, d2=0.16, dH=0.64, bQ=0.11, kz2=7000.0, closes=True, R_unmeasured=False, defects_sha256="d" * 64,
                 test=dict(lam=0.8, Z=0.7, C=1.0e9, R=1.0e-17, radius=6.7e-17, margin=2.0, ok=True))
    return plan, merged, close


def check():
    bad = []
    def ok(name, c, v=""):
        print(("ok   " if c else "FAIL ") + name, v, flush=True)
        if not c: bad.append(name)
    import tempfile
    d = tempfile.mkdtemp(); poly = os.path.join(d, "poly.json"); open(poly, "w").write('{"w": []}'); other = os.path.join(d, "other.json"); open(other, "w").write('{"w": [1]}')
    plan, merged, close = _planted()
    path = os.path.join(d, "rec.json")
    try: rec = make(plan, merged, close, poly); json.dump(rec, open(path, "w")); ok("a record is made and read back", load(path, poly)["r"] == rec["r"], show(rec))
    except Refused as e: ok("a record is made and read back", False, str(e)); print("exit 1"); return 1
    ok("Z, C, R, r are the closing's moved up", all(rec[k] > float(close["test"][kk]) for k, kk in (("Z", "Z"), ("C", "C"), ("R", "R"), ("r", "radius"))))
    def refused(name, fn):
        try: fn(); ok(name, False, "accepted")
        except Refused as e: ok(name, True, "refused: " + str(e)[:90])
    refused("a center file with another hash", lambda: load(path, other))
    refused("a record without a field", lambda: verify({k: v for k, v in rec.items() if k != "lam"}))
    refused("r below 2 R / (1 - Z)", lambda: verify(dict(rec, r=rec["r"] * 0.9)))
    refused("Z moved to 0.9999 so that the test fails", lambda: verify(dict(rec, Z=0.9999)))
    refused("another rho", lambda: verify(dict(rec, rho="1/20")))
    refused("a closing with a constant below the nodes'", lambda: make(plan, dict(largest=dict(merged["largest"], dN=0.4)), close, poly))
    refused("a closing that does not close", lambda: make(plan, merged, dict(close, test=dict(close["test"], ok=False)), poly))
    refused("a closing on far_box_plan's D 100 values of R", lambda: make(plan, merged, dict(close, R_unmeasured=True, defects_sha256=None), poly))
    refused("a closing without the defect hash", lambda: make(plan, merged, {k: v for k, v in close.items() if k != "defects_sha256"}, poly))
    ok("the record carries the defect hash", rec["defects_sha256"] == "d" * 64)
    refused("a plan without a box", lambda: make({k: v for k, v in plan.items() if k != "box"}, merged, close, poly))
    print("exit", 1 if bad else 0); return 1 if bad else 0


def main():
    cmd = POS[0] if POS else "check"
    if cmd == "check": return check()
    if cmd == "make":
        try: rec = make(json.load(open(KW["plan"])), json.load(open(KW["merge"])), json.load(open(KW["close"])), KW["poly"])
        except Refused as e: print("REFUSED:", e); return 1
        json.dump(rec, open(KW["out"], "w"), indent=1); print(show(rec)); return 0
    if cmd == "show":
        try: print(show(load(POS[1], KW.get("poly"))))
        except Refused as e: print("REFUSED:", e); return 1
        return 0
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main())
