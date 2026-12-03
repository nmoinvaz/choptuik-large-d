#!/usr/bin/env python3
"""PLAN_XI.md amendment 5 (a), #1154: where the branch point s is against D, and how near the xi1 0.10 path comes to a
singular point.

    python3 sheet_verdict.py LOOPLOG... [--judged=JUDGEOUT,...] [--paths=PATHLOG,...] [--csv=FILE]

Each LOOPLOG is a loop_mono.py run's log (the registered run at each D: amendment 4's at D 1000, amendment 5's at
D 2000 and 4000); its judge line is read from the log or from a --judged file of loop_mono.py --judge's output. Per D: the monodromy verdict, s and its exponent from the last approach point, and
whether the last two Domb-Sykes estimates agree to 1e-5 in xi = x / sqrt(D - 2) (decisive with a conclusive verdict).
Then |xi_s| against D and its change per doubling. Each PATHLOG is path_diag.py --xi1=0.10 --locate=40: the smallest
radius of convergence (from the coefficients' decay) along the path, in xi, and the point it is read from.
"""
import csv
import math
import re
import sys

NUM = r"\[?([-0-9.e]+)(?: \+/- [0-9.e-]+)?\]?"
LOC = re.compile(r"located again at %s \+ %sj \(alpha %s \+ %sj" % (NUM, NUM, NUM, NUM))
JUDGE = re.compile(r"^D (\d+), singularity near [^:]+: around it m ([^;]+); enclosing nothing m ([^;]+); (.*)$")
RHO = re.compile(r"--rho=([0-9.]+)")
NEAR = re.compile(r"nearest singularity from x %s \+ %sj: field \d+, radius ([0-9.e+-]+) \(\|a\| decay\)" % (NUM, NUM))
HEAD = re.compile(r"^D (\d+), xi1")
HEAD_L = re.compile(r"^D (\d+): ray to")
AGREE = 1e-5


def loop_row(path, judged=()):
    est, D, verdict, rho, m = [], None, None, None, None
    for line in list(open(path)) + [ln for f in judged for ln in open(f)]:
        g = LOC.search(line)
        if g:
            a = [float(v) for v in g.groups()]
            est.append((complex(a[0], a[1]), complex(a[2], a[3])))
        g = JUDGE.match(line.strip())
        if g and verdict is None and (D is None or int(g.group(1)) == D):  # the log's own judge line first
            D, m, verdict = int(g.group(1)), (g.group(2), g.group(3)), g.group(4)
        g = HEAD_L.match(line)
        if g:
            D = int(g.group(1))
        g = RHO.search(line)
        if g and rho is None:
            rho = float(g.group(1))
    if D is None or not est:
        raise SystemExit("%s: no judge line or no located s" % path)
    rn = math.sqrt(D - 2)
    s, alpha = est[-1]
    agree = abs(est[-1][0] - est[-2][0]) / rn if len(est) > 1 else float("inf")
    conclusive = verdict.startswith("branch point") or verdict.startswith("no monodromy")
    return dict(D=D, rho_x=rho, rho_xi=rho / rn, verdict=verdict, m_around=m[0], m_none=m[1], s_re=s.real,
                s_im=s.imag, xi_abs=abs(s) / rn, xi_arg=math.atan2(s.imag, s.real), alpha=alpha.real,
                last_two_xi=agree, decisive=conclusive and agree <= AGREE, log=path.split("/")[-1])


def path_row(path):
    D, best = None, None
    for line in open(path):
        g = HEAD.match(line)
        if g:
            D = int(g.group(1))
        g = NEAR.search(line)
        if g:
            x, R = complex(float(g.group(1)), float(g.group(2))), float(g.group(3))
            if best is None or R < best[1]:
                best = (x, R)
    rn = math.sqrt(D - 2)
    return dict(D=D, min_radius_xi=best[1] / rn, from_xi_abs=abs(best[0]) / rn,
                from_xi_arg=math.atan2(best[0].imag, best[0].real), log=path.split("/")[-1])


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
    judged = o["judged"].split(",") if o.get("judged") else ()
    rows = sorted((loop_row(f, judged) for f in args), key=lambda r: r["D"])
    print("%-5s %7s %-34s %10s %10s %8s %7s %6s %10s %s" % ("D", "rho_xi", "monodromy", "m around", "m none", "|xi_s|",
                                                           "arg", "alpha", "last two", "decisive"))
    for r in rows:
        print("%-5d %7.4f %-34s %10s %10s %8.5f %7.4f %6.3f %10.1e %s" % (
            r["D"], r["rho_xi"], r["verdict"][:34], r["m_around"], r["m_none"], r["xi_abs"], r["xi_arg"], r["alpha"],
            r["last_two_xi"], "yes" if r["decisive"] else "NO"))
    for a, b in zip(rows, rows[1:]):
        per = (b["xi_abs"] - a["xi_abs"]) / math.log2((b["D"] - 2) / (a["D"] - 2))
        print("|xi_s| from D %d to %d: %+.2e per doubling of D - 2 (reading; below 1e-3 in size keeps |xi_s| > 0.15 "
              "to D 1e5 by a log-D extrapolation: %s)" % (a["D"], b["D"], per, "yes" if abs(per) < 1e-3 else "no"))
        a["per_doubling_to_next"] = per
    prow = [path_row(f) for f in o["paths"].split(",")] if o.get("paths") else []
    for p in sorted(prow, key=lambda r: r["D"]):
        print("path to xi1 0.10 at D %d: smallest radius of convergence %.4f in xi, read from |xi| %.4f, arg %.3f" % (
            p["D"], p["min_radius_xi"], p["from_xi_abs"], p["from_xi_arg"]))
    if "csv" in o:
        keys = list(dict.fromkeys(list(rows[0]) + ["per_doubling_to_next", "min_radius_xi", "kind"]))
        with open(o["csv"], "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            for r in rows:
                w.writerow(dict(r, kind="s"))
            for p in prow:
                w.writerow(dict(kind="path_0.10", D=p["D"], log=p["log"], xi_abs=p["from_xi_abs"],
                                xi_arg=p["from_xi_arg"], min_radius_xi=p["min_radius_xi"]))
        print("wrote %s" % o["csv"])


if __name__ == "__main__":
    main()
