#!/usr/bin/env python3
"""Real growth rates of a form-S echoing solution at one large D: the sign of det M(lam) over a range of real lam and
the zeros it brackets (#1326). The determinant, its secant root and the exact rates are those of hp/form_s_gamma.py.

    python3 second_rates.py gauge STATE.npz ...
        the slicing's gauge rate lam_g = 1 - (n - 1)<a_h^2 - 1> of form-S states (hp/lam_gauge.py's formula on form A's
        vector, a_h from B's slaving), and Delta
    python3 second_rates.py scan OUT.jsonl STATE.npz [--lo=0.1 --hi=12 --n=40 | --lams=a,b,c] [--parts=2] [--threads=3]
            [--kfreeze=state] [--refine=0|1] [--mutate=slave|delta --delta_from=OTHER.npz]
        one record per lam: sign, ln|det M|, the pivot ratio, seconds. Records already in OUT are not redone. --refine=1
        adds 4 points on each side of every dip of ln|det| (a local minimum with no sign change beside it)
    python3 second_rates.py roots OUT.csv STATE.npz --scan=SCAN.jsonl [--parts=2] [--threads=3] [--rtol=1e-9]
        the root inside every interval of SCAN where the sign changes (bracket_root, which never leaves the interval), named
        gauge when within 1e-5 of lam_g, else real rate; one row per root in OUT. det M(0) and det M(1e-9) give the phase
        rate's zero (two determinants)
    python3 second_rates.py check STATE.npz --expect=LAM [--ctol=1e-6] [--it_max=14] [--parts=2] [--threads=3]
            [--mutate=slave|delta --delta_from=OTHER.npz]
        control: the root near LAM must lie within tol of LAM, and det M's zero at the exact rate 0 within tol of 0.
        Exits 1 when either fails. --mutate=slave leaves the rate out of the slaving solves; --mutate=delta puts the
        other state's Delta in place of this one's. Both must exit 1
    python3 second_rates.py rootcheck [--mutate=secant|onesign]
        planted roots: det's of a known zero with a trend of e^(70 lam) and 10 per cent noise, through bracket_root. Exits 1
        when a zero is missed. --mutate=secant uses form_s_gamma's secant from the ends of the interval, --mutate=onesign a
        function that never changes sign; both must exit 1
    python3 second_rates.py qd STATE.npz --lams=a,b,c
        the same determinant in 2 and in 4 parts at each lam: signs equal and ln|det| within --ctol (1e-6); exits 1 if not
    python3 second_rates.py table ROOTS.csv SCAN.csv --roots=a.csv,b.csv --dd=x.jsonl,y.jsonl --qd=u.jsonl,v.jsonl
            --confirm=c.jsonl,d.jsonl [--names=OLD.npz:NEW.npz,...]
        the repository's tables from a run: ROOTS.csv has one row per root of `roots` (a, b) with the quad-double determinants
        at root -+ 1e-4 (confirm) and its status, SCAN.csv every scanned lam of the double-double (dd) and quad-double (qd)
        scans. A root is confirmed when the two quad-double signs differ, not confirmed otherwise. --names renames states

A real scan sees neither complex pairs nor double roots (a double root does not change the sign).
"""
import csv
import json
import math
import os
import sys
import time

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from form_s import form_a_dd, make_solver_s, opts  # noqa: E402
from form_s_gamma import FS_MUT_SLAVE_RATE, det_s, hilo, root  # noqa: E402
from octo_corrector import load_o  # noqa: E402

DEFAULTS = dict(threads="3", parts="2", kfreeze="state", mutate="none", delta_from="", lo="0.1", hi="12", n="40",
                lams="", refine="0", scan="", tol="1e-14", rtol="1e-9", expect="", ctol="1e-6", it_max="14", roots="", dd="", qd="",
                confirm="")
GAUGE_TOL = 1e-5


def setup(path, o):
    """(solver, parts of the state, meta, D, the state's eight parts) for a form-S state"""
    z8, meta = load_o(path)
    if o["mutate"] == "delta":
        zo, _ = load_o(o["delta_from"])
        other = float(sum(float(p[-1]) for p in zo))
        z8 = [np.array(p) for p in z8]
        for p in z8:
            p[-1] = 0.0
        z8[0][-1] = other
    M, nodes = int(meta["M"]), list(meta["nodes"])
    Ds = mp.mpf(meta.get("D_str", repr(meta["D"])))
    kf = meta.get("kfreeze") if o["kfreeze"] == "state" else None if o["kfreeze"] == "none" else int(o["kfreeze"])
    s = make_solver_s(Ds, M, nodes, kt=meta["kt"], kc=meta["kc"], ks=meta["ks"], threads=int(o["threads"]), kfreeze=kf,
                      segs=meta["segs"], mob=float(meta.get("hmob", 0.0)))
    z = [np.ascontiguousarray(p) for p in z8[:int(o["parts"])]]
    return s, z, meta, Ds, z8, kf


def bracket_root(f, a, fa, b, fb, tol=1e-9, it_max=40, log=print):
    """the zero of f in (a, b), f returning (sign, ln|f|) with opposite signs at the ends: (lam, width, evaluations, last ln).
    The trend of ln|f| between the ends is divided out, then regula falsi with the Illinois weights, and a bisection
    whenever two steps have not halved the interval. It never leaves the interval; width is the last bracket's or step's"""
    a, b = mp.mpf(a), mp.mpf(b)
    if fa[0] * fb[0] >= 0:
        raise ValueError(f"no sign change between {float(a)} and {float(b)}")
    c0 = (mp.mpf(fb[1]) - mp.mpf(fa[1])) / (b - a)
    a0, l0 = a, mp.mpf(fa[1])

    def g(lam, v):
        return v[0] * mp.exp(mp.mpf(v[1]) - l0 - c0 * (lam - a0))
    ga, gb = g(a, fa), g(b, fb)
    n, side, hist, last, ln = 0, 0, [b - a], b - a, fb[1]
    prev = None
    while n < it_max and b - a > tol:
        slow = len(hist) > 2 and hist[-1] > hist[-3] / 2
        x = (a + b) / 2 if slow or n == 0 else (a * gb - b * ga) / (gb - ga)
        v = f(x)
        n, ln = n + 1, v[1]
        gx = g(x, v)
        if prev is not None:
            last = abs(x - prev)
        prev = x
        log(f"    lam {mp.nstr(x, 18)}  ln|det| {v[1]:.4f} sign {v[0]:+.0f}  bracket {float(b - a):.2e} step {float(last):.1e}")
        if gx == 0:
            return x, 0.0, n, ln
        if gx * gb > 0:
            b, gb = x, gx
            if side == 1:
                ga /= 2
            side = 1
        else:
            a, ga = x, gx
            if side == -1:
                gb /= 2
            side = -1
        hist.append(b - a)
        if last < tol:
            break
    return prev, float(min(last, b - a)), n, ln


def cmd_rootcheck(argv):
    _, o = opts(argv, DEFAULTS)
    rng = np.random.default_rng(1326)
    ok = True
    for z0, lo, hi in ((1.93, 1.2, 2.3), (6.6999, 5.6, 6.7), (8.9002, 8.9, 10.0), (10.5, 10.0, 11.1), (0.98966, 0.1, 1.2)):
        def f(lam, z0=z0):
            x = float(lam) - z0
            s = 1.0 if o["mutate"] == "onesign" else math.copysign(1.0, x)
            return s, math.log(abs(x) + 1e-300) + 70 * float(lam) - 560 + float(rng.uniform(-0.1, 0.1))
        try:
            if o["mutate"] == "secant":
                r, w, n = root(f, lo, hi, tol=1e-9, log=lambda *_: None)
            else:
                r, w, n, _ = bracket_root(f, lo, f(lo), hi, f(hi), log=lambda *_: None)
        except ValueError as ex:
            print(f"  FAIL planted {z0}: {ex}")
            ok = False
            continue
        good = abs(float(r) - z0) < 1e-6
        ok &= good
        print(f"  {'PASS' if good else 'FAIL'} planted {z0}: found {float(r):.9f}, width {w:.1e}, {n} determinants")
    print("ROOTCHECK " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


def mut_of(o):
    return FS_MUT_SLAVE_RATE if o["mutate"] == "slave" else 0


def lam_g_of(z8, meta):
    from lam_gauge import lam_g
    zh, zl = form_a_dd(z8, meta, 40)
    return lam_g([np.asarray(zh), np.asarray(zl)], meta)


def cmd_gauge(argv):
    pos, o = opts(argv, DEFAULTS)
    for p in pos:
        z8, meta = load_o(p)
        with mp.workdps(40):
            print(f"{os.path.basename(p)}: D {meta.get('D_str', meta['D'])} Delta {mp.nstr(sum(mp.mpf(float(q[-1])) for q in z8), 20)} "
                  f"lam_g {mp.nstr(lam_g_of(z8, meta), 20)}")
    return 0


def read_jsonl(path, key):
    rows = []
    if os.path.exists(path):
        with open(path) as fh:
            rows = [json.loads(ln) for ln in fh if ln.strip()]
    return [r for r in rows if r["state"] == key]


def key_of(path, o):
    return os.path.basename(path) + f"|p{o['parts']}|kf{o['kfreeze']}|{o['mutate']}"


def grid(o):
    if o["lams"]:
        return [float(x) for x in o["lams"].split(",")]
    lo, hi, n = float(o["lo"]), float(o["hi"]), int(o["n"])
    return [lo + (hi - lo) * i / (n - 1) for i in range(n)]


def dips(rows):
    """the intervals either side of every local minimum of ln|det| that has no sign change beside it"""
    r = sorted(rows, key=lambda x: x["lam"])
    out = []
    for i in range(1, len(r) - 1):
        a, b, c = r[i - 1], r[i], r[i + 1]
        if b["lndet"] < a["lndet"] and b["lndet"] < c["lndet"] and a["sign"] == b["sign"] == c["sign"]:
            out += [(a["lam"], b["lam"]), (b["lam"], c["lam"])]
    return out


def cmd_scan(argv):
    pos, o = opts(argv, DEFAULTS)
    out, path = pos
    key = key_of(path, o)
    s, z, meta, Ds, z8, kf = setup(path, o)
    todo = grid(o)
    print(f"{key}: D {mp.nstr(Ds, 12)} M {meta['M']} ks {meta['ks']} kfreeze {kf} parts {o['parts']} threads {o['threads']}", flush=True)
    for rnd in range(2):
        have = {round(r["lam"], 12) for r in read_jsonl(out, key)}
        for lam in todo:
            if round(lam, 12) in have:
                continue
            t = time.time()
            sg, la, piv = det_s(s, z, mp.mpf(lam), mut_of(o))
            rec = dict(state=key, D=mp.nstr(Ds, 12), lam=lam, sign=sg, lndet=la, pivots=piv, sec=round(time.time() - t, 1),
                       parts=int(o["parts"]), kfreeze=kf, mutate=o["mutate"])
            with open(out, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
            cpath = os.path.splitext(out)[0] + ".csv"
            new_csv = not os.path.exists(cpath)
            with open(cpath, "a", newline="") as fh:
                w = csv.writer(fh)
                if new_csv:
                    w.writerow(["state", "D", "lam", "sign", "lndet", "pivots", "sec", "parts", "kfreeze", "mutate"])
                w.writerow([key, rec["D"], repr(lam), f"{sg:+.0f}", f"{la:.9f}", f"{piv:.3e}", rec["sec"], rec["parts"], kf, o["mutate"]])
            print(f"  lam {lam:9.5f} sign {sg:+.0f} ln|det| {la:14.6f} pivots {piv:.2e} [{rec['sec']} s]", flush=True)
            have.add(round(lam, 12))
        if o["refine"] != "1" or rnd == 1 or o["lams"]:
            break
        todo = [a + (b - a) * j / 5 for a, b in dips(read_jsonl(out, key)) for j in range(1, 5)]
        print(f"  refine: {len(todo)} points around the dips", flush=True)
    return 0


def sign_changes(rows):
    r = sorted(rows, key=lambda x: x["lam"])
    return [(a, b) for a, b in zip(r, r[1:]) if a["sign"] != b["sign"]]


def cmd_roots(argv):
    pos, o = opts(argv, DEFAULTS)
    out, path = pos
    key = key_of(path, o)
    s, z, meta, Ds, z8, kf = setup(path, o)
    rows = read_jsonl(o["scan"], key)
    if not rows:
        sys.exit(f"no scan records for {key} in {o['scan']}")
    with mp.workdps(40):
        lg = lam_g_of(z8, meta)
    n = float(Ds) - 2
    found = []
    for a, b in sign_changes(rows):
        t = time.time()
        calls = []

        def f(lam):
            r = det_s(s, z, lam, 0)
            calls.append((float(lam), r[0], r[1]))
            return r[0], r[1]
        lam, step, nd, lnr = bracket_root(f, a["lam"], (a["sign"], a["lndet"]), b["lam"], (b["sign"], b["lndet"]), tol=float(o["rtol"]))
        lr = (0, lnr)
        name = "NOT CONVERGED" if step > 1e-6 else "gauge" if abs(lam - lg) < GAUGE_TOL else "real rate"
        found.append(dict(lam=lam, step=step, nd=nd, ends=(a, b), lnroot=lr[1], name=name, sec=time.time() - t))
        print(f"  root {mp.nstr(lam, 20)} in ({a['lam']:.5f}, {b['lam']:.5f}) last step {step:.1e} {nd} dets, {name}, "
              f"ln|det| ends {a['lndet']:.3f} {b['lndet']:.3f} root {lr[1]:.3f}", flush=True)
    h = mp.mpf("1e-9")
    (s0, v0, _), (s1, v1, _) = det_s(s, z, mp.mpf(0), 0), det_s(s, z, h, 0)
    r0 = s0 * s1 * mp.exp(mp.mpf(v0) - mp.mpf(v1))
    zero = r0 * h / (r0 - 1)
    print(f"  phase rate 0: det M's zero at {float(zero):+.2e} (two dets, ln|det| {v0:.3f} {v1:.3f})", flush=True)
    new = not os.path.exists(out)
    with open(out, "a", newline="") as fh:
        w = csv.writer(fh)
        if new:
            w.writerow("D,state,method,lam,name,sign_lo,sign_hi,lndet_lo,lndet_hi,lndet_root,last_step,dets,parts,kfreeze,note".split(","))
        D = mp.nstr(Ds, 12)
        for r in found:
            a, b = r["ends"]
            w.writerow([D, os.path.basename(path), "bracketed", mp.nstr(r["lam"], 20), r["name"], f"{a['sign']:+.0f}", f"{b['sign']:+.0f}",
                        f"{a['lndet']:.4f}", f"{b['lndet']:.4f}", f"{r['lnroot']:.4f}", f"{r['step']:.1e}", r["nd"], o["parts"], kf,
                        f"bracket ({a['lam']:.5f}, {b['lam']:.5f}); gauge lam_g {mp.nstr(lg, 17)}"])
        w.writerow([D, os.path.basename(path), "two dets at 0 and 1e-9", f"{float(zero):.3e}", "phase", f"{s0:+.0f}", f"{s1:+.0f}",
                    f"{v0:.4f}", f"{v1:.4f}", "", "", 2, o["parts"], kf, "exact rate 0, not a root of the scan"])
    return 0


def cmd_check(argv):
    pos, o = opts(argv, DEFAULTS)
    path = pos[0]
    s, z, meta, Ds, z8, kf = setup(path, o)
    ctol = float(o["ctol"])
    mut = mut_of(o)
    l0 = mp.mpf(o["expect"])
    f = lambda lam: det_s(s, z, lam, mut)[:2]  # noqa: E731
    lam, step, nd = root(f, l0, l0 + mp.mpf("1e-5"), tol=float(o["tol"]), it_max=int(o["it_max"]), log=lambda *_: None)
    e = float(abs(lam - l0))
    h = mp.mpf("1e-9")
    (s0, v0), (s1, v1) = f(mp.mpf(0)), f(h)
    r0 = s0 * s1 * mp.exp(mp.mpf(v0) - mp.mpf(v1))
    zero = r0 * h / (r0 - 1)
    ok1, ok2 = e <= ctol, abs(zero) <= ctol
    print(f"{os.path.basename(path)}: D {mp.nstr(Ds, 12)} parts {o['parts']} mutate {o['mutate']}: root {mp.nstr(lam, 17)} vs "
          f"{o['expect']}: off by {e:.1e} ({'ok' if ok1 else 'BAD'}, {nd} dets, last step {step:.1e}); exact rate 0: det M's zero at "
          f"{float(zero):+.1e} ({'ok' if ok2 else 'BAD'})")
    print(f"check: {'pass' if ok1 and ok2 else 'FAIL'}")
    return 0 if ok1 and ok2 else 1


def cmd_qd(argv):
    pos, o = opts(argv, DEFAULTS)
    path = pos[0]
    ctol = float(o["ctol"])
    res = {}
    for parts in ("2", "4"):
        o2 = dict(o, parts=parts)
        s, z, meta, Ds, z8, kf = setup(path, o2)
        for lam in o["lams"].split(","):
            t = time.time()
            sg, la, piv = det_s(s, z, mp.mpf(lam), 0)
            res[(parts, lam)] = (sg, la, piv)
            print(f"  parts {parts} lam {lam}: sign {sg:+.0f} ln|det| {la:.9f} pivots {piv:.2e} [{time.time() - t:.0f} s]", flush=True)
    bad = 0
    for lam in o["lams"].split(","):
        a, b = res[("2", lam)], res[("4", lam)]
        d = abs(a[1] - b[1])
        ok = a[0] == b[0] and d <= ctol
        bad += not ok
        print(f"lam {lam}: signs {a[0]:+.0f} {b[0]:+.0f}, ln|det| differs by {d:.1e} ({'ok' if ok else 'BAD'})")
    print(f"qd: {'pass' if not bad else 'FAIL'}")
    return 1 if bad else 0


def cmd_table(argv):
    pos, o = opts(argv, DEFAULTS)
    out_roots, out_scan = pos

    names = dict(v.split(":") for v in o.get("names", "").split(",") if v)

    def recs(files):
        out = [json.loads(ln) for f in files.split(",") if f for ln in open(f) if ln.strip()]
        for r in out:
            st = r["state"].split("|")
            r["state"] = "|".join([names.get(st[0], st[0])] + st[1:])
        return out
    conf = recs(o["confirm"])

    def at(state, lam):
        for r in conf:
            if r["state"].split("|")[0] == state and abs(r["lam"] - lam) < 1e-9:
                return r
        return None
    head = ("D,state,name,lam,method,sign_lo,sign_hi,lndet_lo,lndet_hi,lndet_root,last_width,dets,qd_lam_lo,qd_sign_lo,"
            "qd_lndet_lo,qd_lam_hi,qd_sign_hi,qd_lndet_hi,lam_qd,status,note").split(",")
    rows, seen = [], set()
    for f in o["roots"].split(","):
        for r in csv.DictReader(open(f)):
            r["state"] = names.get(r["state"], r["state"])
            if r["name"] == "phase":
                if r["state"] in seen:
                    continue
                seen.add(r["state"])
                rows.append([r["D"], r["state"], "phase (exact rate 0)", r["lam"], "two dets at 0 and 1e-9", r["sign_lo"],
                             r["sign_hi"], r["lndet_lo"], r["lndet_hi"], "", "", 2, "", "", "", "", "", "", "",
                             "exact rate, not a root of the scan", f"det M's zero at {r['lam']}, double-double"])
                continue
            lam = float(r["lam"])
            lg = float(r["note"].split("gauge lam_g ")[1])
            conv = float(r["last_step"]) < 1e-6
            name = "NOT CONVERGED" if not conv else "gauge" if abs(lam - lg) < GAUGE_TOL else "growth" if lam > lg else "real rate"
            lo, hi = at(r["state"], lam - 1e-4), at(r["state"], lam + 1e-4)
            if not conv:
                status = "not converged"
            elif lo is None or hi is None:
                status = "not confirmed (no quad-double pair)"
            elif lo["sign"] != hi["sign"]:
                status = "confirmed"
            else:
                status = f"not confirmed (quad-double signs {lo['sign']:+.0f} {hi['sign']:+.0f})"
            ends = r["note"].split("bracket (")[1].split(")")[0].split(",")
            lam_qd = ""
            if lo and hi and lo["sign"] != hi["sign"]:
                c = (float(r["lndet_hi"]) - float(r["lndet_lo"])) / (float(ends[1]) - float(ends[0]))
                rho = math.exp(hi["lndet"] - lo["lndet"] - c * (hi["lam"] - lo["lam"]))
                lam_qd = f"{(hi['lam'] + rho * lo['lam']) / (1 + rho):.8f}"
            note = f"bracket ({ends[0].strip()}, {ends[1].strip()})" + (
                f"; lam_g {lg:.17g}, dd offset {lam - lg:+.2e}" + (f", qd offset {float(lam_qd) - lg:+.1e}" if lam_qd else "")
                if name == "gauge" else "")
            rows.append([r["D"], r["state"], name, r["lam"], "bracket_root, double-double", r["sign_lo"], r["sign_hi"],
                         r["lndet_lo"], r["lndet_hi"], r["lndet_root"], r["last_step"], r["dets"]]
                        + ([f"{lam - 1e-4:.12f}", f"{lo['sign']:+.0f}", f"{lo['lndet']:.4f}"] if lo else ["", "", ""])
                        + ([f"{lam + 1e-4:.12f}", f"{hi['sign']:+.0f}", f"{hi['lndet']:.4f}"] if hi else ["", "", ""])
                        + [lam_qd, status, note])
    with open(out_roots, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(head)
        w.writerows(rows)
    sc = []
    for kind in ("dd", "qd"):
        for r in recs(o[kind]):
            st, par = r["state"].split("|")[0], r["parts"]
            sc.append([r["D"], st, par, repr(r["lam"]), f"{r['sign']:+.0f}", f"{r['lndet']:.6f}", f"{r['pivots']:.3e}", r["sec"]])
    sc.sort(key=lambda x: (x[1], int(x[2]), float(x[3])))
    with open(out_scan, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow("D,state,parts,lam,sign,lndet,pivots,sec".split(","))
        w.writerows(sc)
    print(f"{len(rows)} root rows, {len(sc)} scan rows")
    return 0


def main():
    cmds = dict(gauge=cmd_gauge, scan=cmd_scan, roots=cmd_roots, check=cmd_check, qd=cmd_qd, rootcheck=cmd_rootcheck, table=cmd_table)
    if len(sys.argv) < 2 or sys.argv[1] not in cmds or (len(sys.argv) < 3 and sys.argv[1] != "rootcheck"):
        sys.exit(__doc__)
    with mp.workdps(60):
        return cmds[sys.argv[1]](sys.argv[2:])


if __name__ == "__main__":
    sys.exit(main())
