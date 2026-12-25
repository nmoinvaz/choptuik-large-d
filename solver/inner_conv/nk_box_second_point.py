#!/usr/bin/env python3
"""The second program's certificates at one D, set beside the stored Delta, nk_point.py's enclosure and the box
certificate (#89, proof/A_finite_D.md). Writes data/nk_box_second_point.csv.

    python3 nk_box_second_point.py --run=DIR --box=CENTRE:DIR:CUT,... [--out=FILE] [--check]
        [--mutate=stored|e|overlap|cone]
    python3 nk_box_second_point.py --selftest [--mutate=nod|r09|c05|nodb|rmin|now]

DIR holds, for each D:  centre/e_D.json.gz and box/D/interval_0_of_1.json (this program),
nkp/c_D.json and logs/nkp_D.log (nk_point.py --save), and centre/off_D.json.gz (the centre at e (1 + 1e-6)).
--box are the parts of nk_box_second.py cover. --mutate=stored moves every stored Delta by 10 radii;
--mutate=e puts the centre at e (1 + 1e-6) in place of the one at e in both joins. --mutate=overlap moves
nk_point.py's Delta by 10 times both radii. --mutate=cone takes the norm of c 3 times larger. Each must exit 1.

The verdicts are the functions distance, theirs_in_mine, mine_in_theirs, box_join and cone_holds, in exact fractions
and in balls. --selftest runs them on made centres and radii with known answers, and each fault of --mutate in them
(nod: d left out of the joins; r09: nk_point's r times 0.9; c05: m times 0.5; nodb: the box join without its distance;
rmin: the joins against r_min; now: omega left out of the distance) must exit 1.
"""
import argparse
import csv
import io
import json
import os
import re
import sys
from fractions import Fraction

from flint import arb, ctx

import c_change_89 as cc
import nk_box_second as nb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import dd_parts  # noqa: E402

DS = (100000, 10000, 1000, 300)
NAMES = ("D e J Jw JC rho Z Z_at Y0 Z2 rmin rmax Delta Delta_rad stored_Delta stored_minus_Delta distance_over_rad "
         "inside nkp_Z nkp_r nkp_Delta nkp_Delta_err Delta_balls_overlap centre_distance theirs_in_mine "
         "mine_in_theirs box_a box_b box_distance box_rmin box_rmax point_in_box abs_Y01 c_bound e_c_bound_squared "
         "code_sha256").split()
ONE = 1 << nb.S


def mine(path, t=Fraction(0), span=None):
    """{(power, harmonic): (re, im)}, omega and rho of a centre of this program, exact; span: the box interval [a, b]
    whose degree KDEG centre is evaluated at e = t"""
    cen, _ = nb.load_centre(path)
    if span:
        a, b = span
        c, t = nb.shift_to(cen, a, b, nb.KDEG), (2 * t - a - b) / (b - a)
    else:
        assert cen["amin"] == cen["bmax"]
        c = nb.shift_to(cen, cen["amin"], cen["amin"], nb.KDEG)
    at = lambda v: sum((int(x) * t ** k for k, x in enumerate(v)), Fraction(0)) / ONE
    re_, im_ = c["Y"]
    mus = nb.harm(nb.MC)
    Y = {(p, int(mu)): (at(re_[:, p, i]), at(im_[:, p, i]))
         for p in range(re_.shape[1]) for i, mu in enumerate(mus)}
    return Y, at(c["w"]), nb.RHO, cen["amin"]


def theirs(path):
    """the same of a centre saved by nk_point.py: [power, harmonic, re, im, rest of re, rest of im]"""
    d = json.load(open(path))
    Y = {}
    for v in d["Y"]:
        re_, im_ = (Fraction(v[2 + k]) + (Fraction(v[4 + k]) if len(v) > 4 else 0) for k in (0, 1))
        assert v[1] % 2 or abs(re_) + abs(im_) < 1e-30, "Y has an even harmonic"
        Y[v[0], v[1]] = (re_, im_)
    return Y, Fraction(d["omega"]), Fraction(d["rho"])


PACK_REL = Fraction(1, 2 ** 100)    # nk_point's pack keeps an entry as two doubles: the rest is below 2^-106 of it
PACK_DROP = Fraction(1, 10 ** 40)   # and drops the entries up to this size
PACK_OMEGA = Fraction(1, 10 ** 48)  # omega is saved with 50 digits
FAULT = None
FAULTS = ("nod", "r09", "c05", "nodb", "rmin", "now")


def upper_fraction(x):
    """the upper end of a ball as an exact fraction"""
    m, ex = x.upper().man_exp()
    return Fraction(int(m)) * Fraction(2) ** int(ex)


def distance(a, wa, rho_a, b, wb, rho_b, rho, packed=False):
    """an upper bound, an exact fraction, of ||a - b|| + |wa - wb| in the norm of radius rho, from the stored values in balls
    of 256 bits; packed: b is a centre saved by nk_point.py, whose rounding to two doubles, dropped entries and omega's digits
    are added"""
    assert rho <= rho_a and rho <= rho_b
    zero = (Fraction(0), Fraction(0))
    fa, fb = rho / rho_a, rho / rho_b
    top = max(p for p, _ in (*a, *b))
    pa, pb = [Fraction(1)], [Fraction(1)]
    for _ in range(top):
        pa.append(pa[-1] * fa)
        pb.append(pb[-1] * fb)
    total, size_b = arb(0), arb(0)
    for key in set(a) | set(b):
        x, y = a.get(key, zero), b.get(key, zero)
        re_ = cc.exact(x[0] * pa[key[0]] - y[0] * pb[key[0]])
        im_ = cc.exact(x[1] * pa[key[0]] - y[1] * pb[key[0]])
        total += (re_ * re_ + im_ * im_).sqrt()
        if packed and key in b:
            size_b += (cc.exact(y[0] * pb[key[0]]) ** 2 + cc.exact(y[1] * pb[key[0]]) ** 2).sqrt()
    out = upper_fraction(total) + (0 if FAULT == "now" else abs(wa - wb))
    if packed:
        positions = (top + 1) * (max(abs(m) for _, m in (*a, *b)) + 1)
        out += (positions - len(b)) * PACK_DROP + PACK_REL * upper_fraction(size_b) + PACK_OMEGA
    return out


def theirs_in_mine(d, rt, r0, r1):
    """nk_point's ball of radius rt, a distance d from mine, lies within mine of radius r1"""
    return (0 if FAULT == "nod" else d) + (rt * Fraction(9, 10) if FAULT == "r09" else rt) <= (r0 if FAULT == "rmin" else r1)


def mine_in_theirs(d, rt, r0):
    """my ball of radius r0 lies within nk_point's of radius rt"""
    return (0 if FAULT == "nod" else d) + r0 <= (rt * Fraction(9, 10) if FAULT == "r09" else rt)


def box_join(db, r0, box_rmin, box_rmax):
    """my ball of radius r0, a distance db from the centre of the box's, lies within the box's of radius box_rmax"""
    return (0 if FAULT == "nodb" else db) + r0 <= (box_rmin if FAULT == "rmin" else box_rmax)


def cone_holds(e, m, rho):
    """e m^2 < rho, for the bound m of the norm of c"""
    return e * (m * Fraction(1, 2) if FAULT == "c05" else m) ** 2 < rho


def stored(D):
    with open(os.path.join(HERE, "..", "..", "hp", "data", "delta_all.csv")) as f:
        rows = [r for r in csv.DictReader(f) if dd_parts.D_exact(r) == D]
    assert len(rows) == 1
    row = rows[0]
    return arb(row["Delta"]), row["Delta"]     # a decimal string written to be read as one (dd_parts.py)


def nkp_log(path):
    text = open(path).read()
    f = r"([-+.\de]+)"
    Z = re.search(rf"\s+Z = {f}", text).group(1)
    r = re.search(rf"; r {f}: R \+", text).group(1)
    d = re.search(rf"^CLOSES: .*?Delta = \[{f} \+/- {f}\]", text, re.M)
    assert d and re.search(r"^exit 0$", text, re.M), f"{path} does not close"
    return Z, r, d.group(1), d.group(2)


def box_part(parts, e):
    for part in parts.split(","):
        centre, out, cut = part.split(":")
        for k in range(int(cut)):
            path = os.path.join(out, f"interval_{k}_of_{cut}.json")
            r = json.load(open(path))
            if Fraction(r["a"]) <= e <= Fraction(r["b"]):
                cen_hash = nb.load_centre(centre)[1]
                assert r["centre_sha256"] == cen_hash and r["closes"] and nb.radius_test(r), path
                return centre, r
    raise SystemExit(f"no box interval holds e = {e}")


def one(D, run, parts, mutate):
    e = Fraction(1, D - 2)
    rec = json.load(open(os.path.join(run, "box", str(D), "interval_0_of_1.json")))
    path = os.path.join(run, "centre", f"e_{D}.json.gz")
    assert rec["a"] == rec["b"] == str(e) and rec["centre_sha256"] == nb.load_centre(path)[1]
    assert rec["closes"] and nb.radius_test(rec), f"D = {D} does not close"
    Y, w, rho, at = mine(path)
    assert at == e and str(rho) == rec["rho"]
    r0, r1 = Fraction(rec["rmin"]), Fraction(rec["rmax"])
    wx = arb(w.numerator) / w.denominator
    Delta = 2 * arb.pi() / (wx + arb(0, rec["rmin"]))
    mid, rad = Delta.mid(), Delta.rad()
    value, text = stored(D)
    if mutate == "stored":
        value = value + 10 * rad
    off = value - mid
    over = float(abs(off).mid() / rad)
    inside = bool(Delta.contains(value))
    if mutate == "e":
        Y, w, _, at = mine(os.path.join(run, "centre", f"off_{D}.json.gz"))
        assert at == e * Fraction(1000001, 1000000)
    Yt, wt, rhot = theirs(os.path.join(run, "nkp", f"c_{D}.json"))
    tZ, tr, tD, tDe = nkp_log(os.path.join(run, "logs", f"nkp_{D}.log"))
    assert rhot == rho, "the two programs' norms differ"
    # the log prints three digits: existence needs the radius rounded up, uniqueness rounded down
    rt, ru = Fraction(tr) * Fraction(1006, 1000), Fraction(tr) / Fraction(1006, 1000)
    d = distance(Y, w, rho, Yt, wt, rhot, rho, packed=True)
    a_in, b_in = theirs_in_mine(d, rt, r0, r1), mine_in_theirs(d, ru, r0)
    other = arb(tD) + arb(0, arb(tDe))
    if mutate == "overlap":
        other += 10 * (rad + arb(tDe))
    overlap = bool(Delta.overlaps(other))
    centre, box = box_part(parts, e)
    Yb, wb, rhob, _ = mine(centre, e, (Fraction(box["a"]), Fraction(box["b"])))
    db = distance(Yb, wb, rhob, Y, w, rho, rhob)
    in_box = box_join(db, r0, Fraction(box["rmin"]), Fraction(box["rmax"]))
    cone = cc.certify(e, rho, cc.centre_norms(path), rec["eps_all"], rec["rmax"], "cone" if mutate == "cone" else None)
    assert cone, f"D = {D}: the change of c does not close"
    nc, ecc = cc.fl(cone["m"]), cc.fl(cone["cone"])
    y01 = abs(complex(*map(float, mine(path)[0][0, 1])))
    row = [D, str(e), rec["J"], rec["Jw"], rec["JC"], rec["rho"], "%.4f" % rec["Z"], "%s %s" % tuple(rec["Z_near_at"]),
           "%.3e" % rec["Y0"], "%.3e" % rec["Z2"], "%.4e" % r0, "%.4e" % r1, mid.str(30, radius=False),
           "%.3e" % float(rad),
           text, off.str(4, radius=False), "%.3e" % over, "yes" if inside else "no", tZ, tr, tD, tDe,
           "yes" if overlap else "no", "%.3e" % float(d),
           "yes" if a_in else "no", "yes" if b_in else "no", box["a"], box["b"], "%.3e" % float(db), "%.4e" % box["rmin"],
           "%.4e" % box["rmax"], "yes" if in_box else "no", "%.4f" % y01, "%.6f" % nc,
           "%.3e" % ecc, rec["code_sha256"]]
    good = inside and overlap and (a_in or b_in) and in_box and cone["ok"] and cone_holds(e, upper_fraction(cone["m"]), rho)
    print(f"D = {D}: Z {row[6]}, r_min {row[10]}, r_max {row[11]}; Delta {row[12]} +- {row[13]}")
    print(f"  stored - Delta = {row[15]}, {row[16]} radii: {'inside' if inside else 'OUTSIDE'}")
    print(f"  nk_point: centres {float(d):.3e} apart, its r {tr}; theirs in mine {row[24]}, "
          f"mine in theirs {row[25]}; Delta balls {'overlap' if overlap else 'DO NOT overlap'}")
    print(f"  box [{box['a']}, {box['b']}]: centres {float(db):.3e} apart, r_max {box['rmax']:.3e}; "
          f"{'same solution' if in_box else 'NOT shown to be the same'}")
    print(f"  |Y(0, 1)| = {row[32]}; e m^2 <= {row[34]} against rho = {float(rho):.4f}, m = {row[33]} bounds |c| within r_max of the centre")
    return row, good


def selftest():
    """made centres and radii with known answers, through the functions the verdicts use"""
    F = Fraction
    results = []

    def check(name, got, want):
        results.append(got == want)
        print(f"  {name}: {got}, expected {want}: {'ok' if got == want else 'FAILS'}")

    a = {(0, 1): (F(3), F(0)), (2, 1): (F(0), F(4))}
    b = {(0, 1): (F(0), F(4)), (1, 3): (F(8), F(6))}
    known = F(27, 2)                      # 5 + 1 + 5/2 from the entries and 5 from omega, at rho 1/16 of 1/8 and 1/4
    for packed in (False, True):
        d = distance(a, F(7), F(1, 8), b, F(2), F(1, 4), F(1, 16), packed)
        check(f"distance, packed {packed}, at least the known 27/2", d >= known, True)
        check(f"distance, packed {packed}, within 1e-28 of it", d - known < F(1, 10 ** 28), True)
    check("distance, packed: the 10 absent positions add 1e-39", d - known > F(9, 10 ** 40 * 10), True)
    check("theirs in mine: d 2, rt 5, r_max 10", theirs_in_mine(F(2), F(5), F(1), F(10)), True)
    check("theirs in mine: d 8, rt 5", theirs_in_mine(F(8), F(5), F(1), F(10)), False)
    check("theirs in mine: d 0, rt 10.5", theirs_in_mine(F(0), F(21, 2), F(1), F(10)), False)
    check("mine in theirs: d 2, rt 5, r_min 1", mine_in_theirs(F(2), F(5), F(1)), True)
    check("mine in theirs: d 8, rt 5", mine_in_theirs(F(8), F(5), F(1)), False)
    check("mine in theirs: d 0, rt 1.05", mine_in_theirs(F(0), F(21, 20), F(1)), True)
    check("box join: db 3, r_min 1 in the box's 2 to 10", box_join(F(3), F(1), F(2), F(10)), True)
    check("box join: db 11", box_join(F(11), F(1), F(2), F(10)), False)
    check("cone: e 1, m 3/2, rho 1", cone_holds(F(1), F(3, 2), F(1)), False)
    check("cone: e 1, m 1/2, rho 1", cone_holds(F(1), F(1, 2), F(1)), True)
    return all(results)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run")
    ap.add_argument("--box")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--out", default=os.path.join(HERE, "data", "nk_box_second_point.csv"))
    ap.add_argument("--check", action="store_true", help="compare with --out, write nothing")
    ap.add_argument("--mutate", choices=["stored", "e", "overlap", "cone", *FAULTS])
    cfg = ap.parse_args()
    ctx.prec = 256
    if cfg.selftest:
        global FAULT
        if cfg.mutate not in (None, *FAULTS): ap.error("--selftest takes only the faults of its --mutate")
        FAULT = cfg.mutate
        ok = selftest()
        print("selftest:", "PASS" if ok else "FAIL")
        return 0 if ok else 1
    if not (cfg.run and cfg.box) or cfg.mutate in FAULTS: ap.error("--run and --box are required, and the faults are for --selftest")
    rows, ok = [], True
    for D in DS:
        row, good = one(D, cfg.run, cfg.box, cfg.mutate)
        rows.append(row)
        ok &= good
    out = io.StringIO()
    csv.writer(out, lineterminator="\n").writerows([NAMES, *rows])
    if cfg.check:
        same = out.getvalue() == open(cfg.out).read()
        print(f"{cfg.out}: {'the records give it' if same else 'DIFFERS from the records'}")
        ok &= same
    elif not cfg.mutate:
        with open(cfg.out, "w", newline="") as f:
            f.write(out.getvalue())
        print(f"{len(rows)} rows written to {cfg.out}")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
