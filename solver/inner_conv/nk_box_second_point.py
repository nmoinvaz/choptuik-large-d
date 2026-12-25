#!/usr/bin/env python3
"""The second program's certificates at one D, set beside the stored Delta, nk_point.py's enclosure and the box
certificate (#89, proof/A_finite_D.md). Writes data/nk_box_second_point.csv.

    python3 nk_box_second_point.py --run=DIR --box=CENTRE:DIR:CUT,... [--out=FILE] [--check]
        [--mutate=stored|e|overlap|cone]

DIR holds, for each D:  centre/e_D.json.gz and box/D/interval_0_of_1.json (this program),
nkp/c_D.json and logs/nkp_D.log (nk_point.py --save), and centre/off_D.json.gz (the centre at e (1 + 1e-6)).
--box are the parts of nk_box_second.py cover. --mutate=stored moves every stored Delta by 10 radii;
--mutate=e puts the centre at e (1 + 1e-6) in place of the one at e in both joins. --mutate=overlap moves
nk_point.py's Delta by 10 times both radii. --mutate=cone takes 100 times the norm of c. Each must exit 1.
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

import nk_box_second as nb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import dd_parts  # noqa: E402

DS = (100000, 10000, 1000, 300)
NAMES = ("D e J Jw JC rho Z Z_at Y0 Z2 rmin rmax Delta Delta_rad stored_Delta stored_minus_Delta distance_over_rad "
         "inside nkp_Z nkp_r nkp_Delta nkp_Delta_err Delta_balls_overlap centre_distance theirs_in_mine "
         "mine_in_theirs box_a box_b box_distance box_rmin box_rmax point_in_box abs_Y01 norm_c e_norm_c_squared "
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


def norm_c(path):
    """the norm of the field c of a centre at one e (the file's own, not a bound over the ball around it)"""
    cen, _ = nb.load_centre(path)
    c = nb.shift_to(cen, cen["amin"], cen["amin"], nb.KDEG)["c"]
    return sum(abs(complex(x / ONE, y / ONE)) for x, y in zip(c[0][0].flat, c[1][0].flat))


def theirs(path):
    """the same of a centre saved by nk_point.py: [power, harmonic, re, im, rest of re, rest of im]"""
    d = json.load(open(path))
    Y = {}
    for v in d["Y"]:
        re_, im_ = (Fraction(v[2 + k]) + (Fraction(v[4 + k]) if len(v) > 4 else 0) for k in (0, 1))
        assert v[1] % 2 or abs(re_) + abs(im_) < 1e-30, "Y has an even harmonic"
        Y[v[0], v[1]] = (re_, im_)
    return Y, Fraction(d["omega"]), Fraction(d["rho"])


def distance(a, wa, rho_a, b, wb, rho_b, rho):
    """an upper bound of ||a - b|| + |wa - wb| in the norm of radius rho"""
    assert rho <= rho_a and rho <= rho_b
    zero = (Fraction(0), Fraction(0))
    fa, fb = rho / rho_a, rho / rho_b
    pa, pb = [Fraction(1)], [Fraction(1)]
    for _ in range(max(p for p, _ in (*a, *b))):
        pa.append(pa[-1] * fa)
        pb.append(pb[-1] * fb)
    total = 0.0
    for key in set(a) | set(b):
        x, y = a.get(key, zero), b.get(key, zero)
        total += abs(complex(float(x[0] * pa[key[0]] - y[0] * pb[key[0]]),
                             float(x[1] * pa[key[0]] - y[1] * pb[key[0]])))
    return (total + float(abs(wa - wb))) * (1 + 1e-9) + 1e-24      # 1e-24: the entries and digits nk_point drops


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
    r0, r1 = rec["rmin"], rec["rmax"]
    wx = arb(w.numerator) / w.denominator
    Delta = 2 * arb.pi() / (wx + arb(0, r0))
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
    rt = float(tr) * 1.006                                       # the log prints three digits
    d = distance(Y, w, rho, Yt, wt, rhot, rho)
    a_in, b_in = d + rt <= r1, d + r0 <= rt
    other = arb(tD) + arb(0, arb(tDe))
    if mutate == "overlap":
        other += 10 * (rad + arb(tDe))
    overlap = bool(Delta.overlaps(other))
    centre, box = box_part(parts, e)
    Yb, wb, rhob, _ = mine(centre, e, (Fraction(box["a"]), Fraction(box["b"])))
    db = distance(Yb, wb, rhob, Y, w, rho, rhob)
    in_box = db + r0 <= box["rmax"]
    nc = norm_c(path) * (100 if mutate == "cone" else 1)
    y01 = abs(complex(*map(float, mine(path)[0][0, 1])))
    row = [D, str(e), rec["J"], rec["Jw"], rec["JC"], rec["rho"], "%.4f" % rec["Z"], "%s %s" % tuple(rec["Z_near_at"]),
           "%.3e" % rec["Y0"], "%.3e" % rec["Z2"], "%.4e" % r0, "%.4e" % r1, mid.str(30, radius=False),
           "%.3e" % float(rad),
           text, off.str(4, radius=False), "%.3e" % over, "yes" if inside else "no", tZ, tr, tD, tDe,
           "yes" if overlap else "no", "%.3e" % d,
           "yes" if a_in else "no", "yes" if b_in else "no", box["a"], box["b"], "%.3e" % db, "%.4e" % box["rmin"],
           "%.4e" % box["rmax"], "yes" if in_box else "no", "%.4f" % y01, "%.4f" % nc,
           "%.3e" % (float(e) * nc * nc), rec["code_sha256"]]
    good = inside and overlap and (a_in or b_in) and in_box and float(e) * nc * nc < float(rho)
    print(f"D = {D}: Z {row[6]}, r_min {row[10]}, r_max {row[11]}; Delta {row[12]} +- {row[13]}")
    print(f"  stored - Delta = {row[15]}, {row[16]} radii: {'inside' if inside else 'OUTSIDE'}")
    print(f"  nk_point: centres {d:.3e} apart, its r {tr}; theirs in mine {row[24]}, "
          f"mine in theirs {row[25]}; Delta balls {'overlap' if overlap else 'DO NOT overlap'}")
    print(f"  box [{box['a']}, {box['b']}]: centres {db:.3e} apart, r_max {box['rmax']:.3e}; "
          f"{'same solution' if in_box else 'NOT shown to be the same'}")
    print(f"  |Y(0, 1)| = {row[32]}; e ||c||^2 = {row[34]} against rho = {float(rho):.4f}")
    return row, good


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--box", required=True)
    ap.add_argument("--out", default=os.path.join(HERE, "data", "nk_box_second_point.csv"))
    ap.add_argument("--check", action="store_true", help="compare with --out, write nothing")
    ap.add_argument("--mutate", choices=["stored", "e", "overlap", "cone"])
    cfg = ap.parse_args()
    ctx.prec = 256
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
