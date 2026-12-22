#!/usr/bin/env python3
"""Inputs of capd_flow from the stored runs, and the comparison of its enclosures with theirs, for any odd M. Exact
rational arithmetic (../review_189/stored.py's readers); no python-flint and no code of the runs under test.

    flow_io.py start6b1 <ray.json> <out> [--set=J] [--perturb=i:delta] [--mutate=box]
        the covering's C^1 set at |u| = rho_J on the start ray (0: the start data, else the arb ray's set):
        x = c, C = the derivative columns V = cV + QV qV, r0 = dx, B = Q, r = q, in capd_flow's variables.
        --mutate=box puts the box of Q q into x instead. At M = 5 Q q is a needle, 1e-12 long and 1e-22 thin, and its
        box grows to 92 times the stored radii along row 17: every component overlaps, and run_full.py's width rule fails
    flow_io.py path6b1 <ray.json> <row_JJ_inputs.json> <out> [--from=I] [--rayonly=K] [--stops=N]
        the ray legs I+1 .. J (tags ray<i>), then row J's arc with a stop at each disc (tags arc<J>_<k>), or at the
        first N; --rayonly=K: the legs I+1 .. K alone
    flow_io.py b1 <ray.json> <row_JJ_inputs.json | -> <log> [<log> ...] [--expect=overlap|miss] [--json=f.json]
        each BOX rayJ against ray.json "starts"[J], each BOX arcJ_k against the state box of disc k of row J
A comparison passes when the boxes overlap in every component at every stop: both enclose the same solution set over X,
so two valid runs cannot be disjoint. --expect=miss (a mutated run) passes only when some component is disjoint. How
many of capd_flow's intervals lie inside the stored ones, and the ratio of the radii, are printed and are not criteria.
--perturb adds delta to coordinate i of the start box (a mutation).

    flow_io.py same <log> <log> [--factor=2]
        two runs of the same flow, on two machines: at every stop they share, every component must overlap and the two
        radii be within the factor. Equal intervals are counted and not required
"""
import json
import math
import os
import re
import sys
from decimal import Decimal
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "review_189"))
import stored as S  # noqa: E402

KAPPA = 100                                  # the stored runs carry kappa (C - delta_nu0), capd_flow C - delta_nu0


def load(fn):
    with open(fn) as fh:
        return json.load(fh)


def scale(a, q):
    """the interval a times the positive rational q"""
    return (a[0] * q, a[1] * q)


def ncomp(M):
    return 3 * M + 4


def unit(M, k):
    """the factor from the stored component k to capd_flow's"""
    return Fraction(1, KAPPA) if k >= 2 * (M + 1) else Fraction(1)


def matvec(A, v):
    out = []
    for row in A:
        lo = hi = Fraction(0)
        for a, b in zip(row, v):
            if a != (0, 0) and b != (0, 0):
                p = S.imul(a, b)
                lo, hi = lo + p[0], hi + p[1]
        out.append((lo, hi))
    return out


def start6b1(ray, out, opt):
    d = load(ray)
    M, J = d["M"], opt.get("set", "0")
    st = d["sets"][J]
    nc, n, m = ncomp(M), len(st["c"]), len(st["dx"])      # n: the state, w and A
    assert n == nc + 2 and m == M + 1
    Q, QV = ([[S.arb_str(v) for v in r] for r in st[k]] for k in ("Q", "QV"))
    q = [S.arb_str(v) for v in st["q"]]
    qV = [[S.arb_str(v) for v in r] for r in st["qV"]]
    frame = []
    if opt.get("mutate") != "box":        # as many columns of Q as the state has components, longest first
        frame = sorted(range(2 * n), key=lambda j: -S.rad(q[j]))[:2 * nc + 1]
    Qq = matvec(Q, [(Fraction(0),) * 2 if j in frame else v for j, v in enumerate(q)])
    cols = [matvec(QV, [qV[i][j] for i in range(2 * n)]) for j in range(m)]
    x, C, B = [], [], []
    for k in range(nc + 1):                               # the last one is w, real
        f = unit(M, k) if k < nc else Fraction(1)
        for part in range(2 if k < nc else 1):
            x.append(scale(S.iadd(S.arb_str(st["c"][k][part]), Qq[k + part * n]), f))
            C.append([scale(S.iadd(S.arb_str(st["cV"][k][j][part]), cols[j][k + part * n]), f) for j in range(m)])
            B.append([scale(Q[k + part * n][j], f) for j in frame])
    for j in range(m):
        im = S.iadd(S.arb_str(st["cV"][nc][j][1]), cols[j][nc + n])
        assert im[0] <= 0 <= im[1], "dw/dx must be real"
    if "perturb" in opt:
        i, delta = opt["perturb"].split(":")
        x[int(i)] = tuple(v + Fraction(delta) for v in x[int(i)])
    with open(out, "w") as fh:
        fh.write(f"# {os.path.basename(ray)} set {J}, M = {M}\ndim {2 * nc + 1}\ncols {m}\n")
        for i, v in enumerate(x):
            fh.write(f"x {i} {S.iv_line(v)}\n")
        for i, r in enumerate(C):
            for j, v in enumerate(r):
                if v != (0, 0):
                    fh.write(f"C {i} {j} {S.iv_line(v)}\n")
        for i, r in enumerate(B):
            for j, v in enumerate(r):
                fh.write(f"B {i} {j} {S.iv_line(v)}\n")
        for j, k in enumerate(frame):
            fh.write(f"r {j} {S.iv_line(q[k])}\n")
        for j in range(m):
            fh.write(f"r0 {j} {S.iv_line(S.arb_str(st['dx'][j][0]))}\n")
    print(f"start6b1: M = {M}, set {J} at |u| = {d['rho'][int(J)]}: box radius of x "
          f"{max(float(S.rad(v)) for v in x[:-1]):.2e}, longest side of Q q {max(float(S.rad(v)) for v in q):.2e}, "
          f"dx radius {float(S.arb_str(st['dx'][0][0])[1]):.3e}")
    return 0


def path6b1(ray, row, out, opt):
    d = load(ray)
    rho, i0 = d["rho"], int(opt.get("from", "0"))
    lines = ["phi 3 4"]
    if "rayonly" in opt:
        last = int(opt["rayonly"])
    else:
        r = load(row)
        last = int(r["j"])
        assert float(r["rho"]) == rho[last]
    lines += [f"ray {rho[i - 1]!r} {rho[i]!r} ray{i}" for i in range(i0 + 1, last + 1)]
    if "rayonly" not in opt:                              # the stops are binary fractions: Decimal prints them exactly
        at = r["t"][:int(opt.get("stops", "999"))]
        stops = " ".join(f"{Decimal(float(t)):f} arc{last}_{k}" for k, t in enumerate(at))
        lines.append(f"arc {rho[last]!r} 0 {stops}")
    with open(out, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"path6b1: {len(lines) - 1} legs -> {out}")
    return 0


def read_log(fn):
    """(boxes {tag: {i: interval}}, jacobians {tag: {(i, j): interval}}, STOP lines, the line that ends a failed run)"""
    box, jac, stops, failed = {}, {}, {}, None
    with open(fn) as fh:
        for ln in fh:
            p = ln.split()
            if not p:
                continue
            if p[0] == "BOX":
                box.setdefault(p[1], {})[int(p[2])] = (Fraction(p[3]), Fraction(p[4]))
            elif p[0] == "JAC":
                jac.setdefault(p[1], {})[int(p[2]), int(p[3])] = (Fraction(p[4]), Fraction(p[5]))
            elif p[0] == "STOP":
                stops[p[1]] = ln.strip()
            elif p[0] == "FAILED:":
                failed = ln.strip()
    return box, jac, stops, failed


class Tally:
    def __init__(self):
        self.n = self.inside = 0
        self.miss, self.ratio, self.sep, self.r, self.r0 = [], 0.0, 0.0, 0.0, 0.0
        self.ratio_at = self.sep_at = None

    def add(self, name, mine, ref):
        self.n += 1
        self.inside += ref[0] <= mine[0] and mine[1] <= ref[1]
        if not S.overlaps(mine, ref):
            self.miss.append(name)
        a, b = float(S.rad(mine)), float(S.rad(ref))
        self.r, self.r0 = max(self.r, a), max(self.r0, b)
        if a > 0:
            q = a / b if b > 0 else math.inf
            if q > self.ratio:
                self.ratio, self.ratio_at = q, name
        if a + b > 0:
            q = float(abs(S.mid(mine) - S.mid(ref)) / (S.rad(mine) + S.rad(ref)))
            if q > self.sep:
                self.sep, self.sep_at = q, name

    def line(self):
        return (f"overlap {self.n - len(self.miss)}/{self.n}, inside {self.inside}/{self.n}; largest radius "
                f"{self.r:.2e}, stored {self.r0:.2e}; "
                f"worst radius ratio {self.ratio:.2e}; worst |mid diff|/(r + r) {self.sep:.2e}")

    def record(self):
        return dict(n=self.n, missed=len(self.miss), first_missed=self.miss[:6], inside=self.inside, radius=self.r,
                    radius_stored=self.r0, worst_ratio=self.ratio, worst_ratio_at=self.ratio_at, worst_sep=self.sep,
                    worst_sep_at=self.sep_at)


def verdict(tot, failed, stops, opt, rec):
    expect = opt.get("expect", "overlap")
    ok = tot.n > 0 and not tot.miss and failed is None
    good = ok if expect == "overlap" else (tot.n > 0 and bool(tot.miss))
    if failed:
        print(f"capd_flow: {failed}")
    print(f"total over {stops} stops: {tot.line()}")
    print(f"VERDICT (expected: {expect}): {'PASS' if good else 'FAIL'}")
    if "json" in opt:
        with open(opt["json"], "w") as fh:
            rec = dict(rec, total=tot.record(), stops=stops, failed=failed, expect=expect, passed=good)
            json.dump(rec, fh, indent=1)
    return 0 if good else 3


def compare_b1(ray, row, logs, opt):
    d = load(ray)
    M, r = d["M"], (load(row) if row != "-" else None)
    nc = ncomp(M)
    tot, stops, rec, fail = Tally(), 0, [], None
    for log in logs:
        box, _, lines, failed = read_log(log)
        fail = fail or failed
        for tag, b in box.items():
            m = re.fullmatch(r"ray(\d+)|arc(\d+)_(\d+)", tag)
            if not m:
                continue
            if m[1]:
                src = d["starts"][m[1]]
                ref = [(S.arb_str(re_), S.arb_str(im)) for re_, im in src[:nc + 1]]
            else:
                assert r is not None and int(m[2]) == int(r["j"]), f"{tag}: give row {m[2]}'s inputs"
                dk = r["discs"][int(m[3])]
                ref = [(S.manexp(re_), S.manexp(im)) for re_, im in dk["Y0"]] + [(S.manexp(dk["w"][0]), None)]
            t = Tally()
            for who in (t, tot):
                for k in range(nc):
                    for part in (0, 1):
                        who.add(f"{tag}:{2 * k + part}", b[2 * k + part], scale(ref[k][part], unit(M, k)))
                who.add(f"{tag}:w", b[2 * nc], ref[nc][0])
            stops += 1
            print(f"{tag:8s} {t.line()}")
            rec.append(dict(tag=tag, log=os.path.basename(log), stop=lines.get(tag), **t.record()))
    return verdict(tot, fail, stops, opt, dict(M=M, ray=os.path.basename(ray), rows=rec))


def same(a, b, opt):
    A, B = read_log(a)[0], read_log(b)[0]
    factor = Fraction(opt.get("factor", "2"))
    tags = [t for t in A if t in B and t != "start"]
    ok = bool(tags)
    for t in tags:
        rows = [(A[t][i], B[t][i]) for i in A[t]]
        equal = sum(x == y for x, y in rows)
        miss = sum(not S.overlaps(x, y) for x, y in rows)
        r = [(S.rad(x), S.rad(y)) for x, y in rows]
        far = sum(x > factor * y or y > factor * x for x, y in r)
        worst = max([float(max(x / y, y / x)) for x, y in r if x and y] or [1.0])
        ok = ok and len(rows) == len(B[t]) and not miss and not far
        print(f"{t}: {len(rows) - miss} of {len(rows)} overlap, {equal} equal; radii within a factor {worst:.4f}, "
              f"{far} beyond {factor}")
    print(f"SAME FLOW, {len(tags)} stops: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 3


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = {k: v for k, _, v in (a[2:].partition("=") for a in sys.argv[1:] if a.startswith("--"))}
    if args and args[0] == "start6b1":
        return start6b1(args[1], args[2], opt)
    if args and args[0] == "path6b1":
        return path6b1(args[1], args[2], args[3], opt)
    if args and args[0] == "b1":
        return compare_b1(args[1], args[2], args[3:], opt)
    if args and args[0] == "same":
        return same(args[1], args[2], opt)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
