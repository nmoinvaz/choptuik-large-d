"""Gate 2 of #1154 (hp/trackb2/PLAN_START.md): the level basins at the readout radii xi1 0.10-0.175, judged against
B2, with the stored xi1 0.2 probe as the control that must fail.

    python3 gate2_verdict.py --dir=RAW/I1154-mac/gate2 --stored=RAW/I1148-mac/t2b/probe/probe_D1000.json \
        --gate1=RAW/I1154-mac/gate1/gate1.json [--b2=X] [--csv]

B2 is 2e-4 when gate 1 fails (10x the stored start error 2e-5); when gate 1 passes, --b2 must be given. --csv writes
hp/trackb2/trackb2_gate2.csv. Exits 0 when the controls behave as registered, whatever the verdict; 1 otherwise.
"""
import csv
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEVELS = ("P1", "P3", "P5", "P7", "Delta")


def opts(argv):
    return dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))


def judge(g, b2):
    """a group passes at a radius when its basin is valid, resolvable and at least B2; the stored probe has no
    validity or resolvability fields, which count as not shown"""
    return bool(g.get("valid")) and bool(g.get("resolvable")) and g["basin_own_rel"] >= b2


def main():
    o = opts(sys.argv[1:])
    g1 = json.load(open(o["gate1"]))
    if g1["gate1"]["feasible"] and "b2" not in o:
        sys.exit("gate 1 passed: give --b2")
    b2 = float(o.get("b2", "2e-4"))
    runs = {}
    for f in sorted(glob.glob(os.path.join(o["dir"], "probe_xi*.json"))):
        r = json.load(open(f))
        runs[r["xi1"]] = r
    print("B2 %.1e (gate 1 %s); radii %s" % (b2, "passed" if g1["gate1"]["feasible"] else "failed", ", ".join(runs)))
    st0, e = g1["start"], 1 / 998
    et = st0["eps0"] + st0["d1"] * e + st0["d2"] * e ** 2 + st0["a3"] * e ** 3
    print("reported, not a criterion: the Taylor start's error at D 1000, E_T(1/998) = %.2e; 10x that is %.2e" % (
        et, 10 * et))
    rows, ok_ctl = [], True
    print("%-6s" % "xi1" + "".join("%28s" % g for g in LEVELS + ("c0",)))
    for xi, r in runs.items():
        cells = []
        for g in LEVELS + ("c0",):
            v = r["groups"][g]
            p = judge(v, b2)
            cells.append("%10.2e %-5s %-5s %-4s" % (v["basin_own_rel"], "valid" if v["valid"] else "INVAL",
                                                   "res" if v["resolvable"] else "UNRES", "ok" if p else "no"))
            ctl = not 3.6 <= v["quad_ratio_control"] <= 4.4
            ok_ctl &= ctl
            rows.append(dict(D=r["D"], xi1=xi, group=g, sigma_own="%.4g" % v["sigma_own"], c_own="%.4g" % v["c_own"],
                             basin_own_rel="%.4g" % v["basin_own_rel"], s="%.0e" % v["s"],
                             quad_ratio="%.4f" % v["quad_ratio"], quad_ratio_control="%.4f" % v["quad_ratio_control"],
                             valid=int(v["valid"]), resolvable=int(v["resolvable"]), signal="%.4g" % v["signal"],
                             F_star="%.4g" % r["F_star"], kappa_raw="%.4g" % (r["sv"][0] / r["sv"][-1]),
                             at_least_B2=int(p)))
        print("%-6s" % xi + "".join("%28s" % c for c in cells))
    per = {g: [xi for xi, r in runs.items() if judge(r["groups"][g], b2)] for g in LEVELS}
    common = [xi for xi, r in runs.items() if all(judge(r["groups"][g], b2) for g in LEVELS)]
    verdict = all(per[g] for g in LEVELS)
    for g in LEVELS:
        print("  %-5s passes at %s" % (g, ", ".join(per[g]) or "no radius"))
    print("  every level at one radius: %s" % (", ".join(common) or "none"))
    print("GATE 2: %s" % ("PASS" if verdict else "FAIL"))
    st = json.load(open(o["stored"]))
    stored = all(st["groups"][g]["basin_own_rel"] >= b2 for g in LEVELS)
    print("control, stored xi1 0.2: %s (must fail); basins %s" % (
        "passes" if stored else "fails", ", ".join("%s %.1e" % (g, st["groups"][g]["basin_own_rel"]) for g in LEVELS)))
    print("control, q without J d leaves [3.6, 4.4] in every run: %s" % ("yes" if ok_ctl else "NO"))
    ok = ok_ctl and not stored
    for g in LEVELS + ("c0",):
        v = st["groups"][g]
        rows.append(dict(D=st["D"], xi1="0.2", group=g, sigma_own="%.4g" % v["sigma_own"], c_own="%.4g" % v["c_own"],
                         basin_own_rel="%.4g" % v["basin_own_rel"], s="1e-20", quad_ratio="", quad_ratio_control="",
                         valid="", resolvable="", signal="", F_star="%.4g" % st["F_star"],
                         kappa_raw="%.4g" % (st["sv"][0] / st["sv"][-1]), at_least_B2=int(judge(v, b2))))
    if "csv" in o:
        with open(os.path.join(HERE, "trackb2_gate2.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    print("controls: %s" % ("as registered" if ok else "A CONTROL MISBEHAVES"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
