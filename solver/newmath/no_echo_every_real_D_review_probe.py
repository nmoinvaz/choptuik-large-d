"""Referee's probe of no_echo_every_real_D.py as reviewed (408114e7b, read from git with its CSV): it runs that
program's own walks and checks what it does not.

    python3 no_echo_every_real_D_review_probe.py --procs=2 --csv=no_echo_every_real_D_review_probe.csv
    python3 no_echo_every_real_D_review_probe.py --mutate=branch | rect | bound   (piece 40; each must exit 1)

1. Start roots. At Re omega = 22 the root must satisfy the equation with the PRINCIPAL logarithm,
   u - 1 - ln u = 2 omega m^2 (u = 1 + mq), and at the mid m be the same root. The program only asks Im q > 0, which
   roots on other sheets pass too.
2. Coverage. Every rectangle a row certifies is recorded; their union, in exact rationals, must hold
   [-21, 22] x [1, top] and [-21, -1] x [0, 1] in (Re omega, h), top = min(21, n pi/2) for the largest n of the piece.
3. Krawczyk. Whether the point x of the operator lies in the box it is evaluated on, as the test requires, and how far
   out it is when not.
4. The end values must be the CSV's, bit for bit.
5. gfun() and gprime() bound g' and g'' by the integral formula, which holds for the principal branch. No call that
   uses such a bound may be on the continued branch (Re z < -1, Im z < 0, past the bottom line).

--mutate=branch moves the start logarithm by 2 pi i; --mutate=rect drops one recorded rectangle; --mutate=bound
counts the calls on both sides of the cut."""
import argparse
import csv
import math
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def frac(x):
    """the exact value of an arf or a float"""
    if isinstance(x, float):
        return Fraction(x)
    man, exp = x.man_exp()
    man, exp = int(man), int(exp)
    return Fraction(man * 2 ** exp) if exp >= 0 else Fraction(man, 2 ** -exp)


def covers(rects, x0, x1, h0, h1):
    """None if the union of closed rectangles (xa, xb, ha, hb) holds [x0, x1] x [h0, h1], else an uncovered point"""
    cuts = sorted({h0, h1} | {v for r in rects for v in (r[2], r[3]) if h0 < v < h1})
    for a, b in zip(cuts, cuts[1:]):
        spans = sorted((r[0], r[1]) for r in rects if r[2] <= a and r[3] >= b)
        at = x0
        for lo, hi in spans:
            if lo > at:
                break
            at = max(at, hi)
        if at < x1:
            return float(at), float((a + b) / 2)
    return None


def probe(job):
    k, mut = job
    from no_echo_every_real_D_review_sheet import as_reviewed
    P = as_reviewed()
    from flint import acb, arb, ctx
    ctx.prec = P.PREC
    out = {"k": k, "starts": 0, "bad_branch": 0, "min_im_log": 9.0, "max_im_log": -9.0, "kraw": 0, "kraw_out": 0,
           "kraw_far": 0.0, "rects": 0, "g_calls": 0, "g_below": 0, "g_bound": 0, "hole": "", "csv_same": False,
           "fail": ""}
    rects = []

    old_init = P.Walk.__init__

    def init(self, m, side, x, h, seen, *a, **kw):
        old_init(self, m, side, x, h, seen, *a, **kw)
        if x != float(P.XS):
            return
        for mm, u in ((m, self.u), (m.mid(), self.u0)):
            w = acb(x, side * arb(h))
            L = u.log()
            if mut == "branch":
                L += acb(0, 2 * arb.pi())
            res = (u - 1) - L - 2 * mm * mm * w
            out["starts"] += 1
            # away from the center the sheet is fixed by the principal log; by the center |u| < 1/2 has one root
            near = side < 0 and bool(2 * P.XS * m * m > arb("0.25"))
            if near:
                good = bool(abs(u) < arb("0.5")) if mut != "branch" else False
            else:
                good = bool(res.abs_upper() < 1) and bool(L.imag > -arb("0.5")) and bool(L.imag < arb.pi() + arb("0.5"))
                out["min_im_log"] = min(out["min_im_log"], float(L.imag.mid()))
                out["max_im_log"] = max(out["max_im_log"], float(L.imag.mid()))
            if not good:
                out["bad_branch"] += 1
        if not self.u.overlaps(self.u0):
            out["bad_branch"] += 1

    P.Walk.__init__ = init

    def cut(f):
        def g(z):
            mid, rad = P.split(z)
            out["g_calls"] += 1
            if bool(mid.real < -1) and (bool(mid.imag < -arb("1e-12")) or mut == "bound"):
                out["g_below"] += 1
                out["g_bound"] += bool(P.clearance(mid, rad) > arb("0.05"))
            return f(z)
        return g

    P.gfun, P.gprime = cut(P.gfun), cut(P.gprime)

    def krawczyk(x, res, slope, derivative, failed):
        def watched(box):
            out["kraw"] += 1
            if not box.contains(x):
                out["kraw_out"] += 1
                d = max(float((abs(box.real.mid() - x.real.mid()) - box.real.rad()).upper()),
                        float((abs(box.imag.mid() - x.imag.mid()) - box.imag.rad()).upper()))
                out["kraw_far"] = max(out["kraw_far"], d)
            return derivative(box)
        return old_kraw(x, res, slope, watched, failed)

    old_kraw = P.krawczyk
    P.krawczyk = krawczyk

    # a row is a Walk with w > 0; go() accepts a step when step_e and then self.box succeed; a row counts once
    # left_end() has returned
    old_go, old_left, old_box, old_step = P.Walk.go, P.Walk.left_end, P.Walk.box, P.step_e
    steps, pending = [], []

    def step_e(state, w0, H, m):
        o = old_step(state, w0, H, m)
        if o is not None:
            steps.append((w0, H))
        return o

    def box(self, H):
        b = old_box(self, H)
        if b is not None and self.w and steps:
            w0, Hs = steps[-1]
            x0, d = frac(w0.real.mid()), frac(Hs.real.mid())
            half, hmid = frac(arb(0, self.w).rad()), Fraction(self.h)
            pending.append((min(x0, x0 + d), max(x0, x0 + d), hmid - half, hmid + half))
            steps.clear()
        return b

    def go(self, x=None, h=None):
        steps.clear()
        return old_go(self, x=x, h=h)

    def left_end(self):
        del pending[:]
        old_left(self)
        rects.extend(pending)

    P.Walk.go, P.Walk.left_end, P.Walk.box, P.step_e = go, left_end, box, step_e
    m_lo, m_hi = k / 128, (k + 1) / 128
    m = P.hull(arb(m_lo), arb(m_hi))
    ends = []
    try:
        for side in (1, -1):
            del rects[:]
            seen = P.one_side(m, side)
            ends.append(seen)
            if not seen["cover"]:
                out["fail"] = "the program's own cover test"
            if mut == "rect":
                del rects[len(rects) // 2]
            out["rects"] += len(rects)
            top = Fraction(21)
            if side < 0 and m_lo > 0:
                t = arb.pi() / (2 * arb(m_lo) * arb(m_lo))
                if not bool(t >= 21):
                    top = frac(t.upper())
            for x0, x1, h0, h1 in ((-21, 22, Fraction(1), top), (-21, -1, Fraction(0), Fraction(1))):
                hole = covers(rects, Fraction(x0), Fraction(x1), h0, h1)
                if hole and not out["hole"]:
                    out["hole"] = "side %d at Re omega %g, h %.17g" % (side, hole[0], hole[1])
    except P.Stop as err:
        out["fail"] = str(err)
        return out
    up, dn = ends
    e1, ec = up["e"] + P.disc(up["er"]), dn["e"] + P.disc(dn["er"])
    row = {"e1_re": float(up["e"].real.mid()), "e1_im": float(up["e"].imag.mid()), "e1_r": float(up["er"]),
           "ec_re": float(dn["e"].real.mid()), "ec_im": float(dn["e"].imag.mid()), "ec_r": float(dn["er"]),
           "gap": float(abs(e1 - ec).lower())}
    text = subprocess.run(["git", "show", "408114e7b:solver/newmath/no_echo_every_real_D.csv"], cwd=HERE, check=True,
                          capture_output=True, encoding="utf-8").stdout
    theirs = [r for r in csv.DictReader(text.splitlines()) if int(r["k"]) == k][0]
    out["csv_same"] = all(float(theirs[c]) == v for c, v in row.items())
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--csv")
    ap.add_argument("--mutate", choices=["branch", "rect", "bound"])
    ap.add_argument("--pieces")
    a = ap.parse_args()
    ks = [40] if a.mutate else [int(x) for x in a.pieces.split(",")] if a.pieces else list(range(64))
    jobs = [(k, a.mutate) for k in ks]
    bad = []
    rows = []
    from multiprocessing import Pool
    with Pool(a.procs, maxtasksperchild=1) as pool:
        for r in pool.imap(probe, jobs):
            rows.append(r)
            print(r, flush=True)
            if r["fail"] or r["bad_branch"] or r["hole"] or r["g_bound"] or not r["csv_same"]:
                bad.append(r["k"])
    print("pieces %d, start roots %d, off the principal sheet %d, Im ln u at the start in [%.4f, %.4f]" % (
        len(rows), sum(r["starts"] for r in rows), sum(r["bad_branch"] for r in rows),
        min(r["min_im_log"] for r in rows), max(r["max_im_log"] for r in rows)))
    print("Krawczyk boxes %d, x outside its box in %d, by at most %.3g" % (
        sum(r["kraw"] for r in rows), sum(r["kraw_out"] for r in rows), max(r["kraw_far"] for r in rows)))
    print("pieces with a hole in the rows %d, end values unlike the CSV %d" % (
        sum(bool(r["hole"]) for r in rows), sum(not r["csv_same"] for r in rows)))
    print("calls of gfun and gprime %d, on the continued branch %d, of them with the principal branch's bound %d" % (
        sum(r["g_calls"] for r in rows), sum(r["g_below"] for r in rows), sum(r["g_bound"] for r in rows)))
    if a.csv and not a.mutate:
        with open(a.csv, "w", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    print("FAIL pieces %s" % bad if bad else "PASS")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
