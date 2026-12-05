#!/usr/bin/env python3
"""#1190: the planted check of sing_core.sigma_eff for the quad-double rows. A pole at e = -0.061 on T1
(sing_core.truth_spec) is planted on the real rows of sing_data.py's file, each with Gaussian noise of the size the
table gives it: the table's err for a qd row, but not below FLOOR (the scatter of the rows whose err is a solver
tolerance, sing_noise.py), and sigma_eff for every other row. The fits then take sigma_eff as the checkout has it,
through sing_types.ratscan and front_summary. Cuts as the real runs: D >= 16 without run up6 ('16x', the front pole
of README I1098) and D >= 36 ('36'); Ms 2 to 6, one accepted fit past the first per M, thin_dd 120.

    cd hp && python3 sing_sigma_check.py DATA [--seeds=6] [--cuts=16x,36] [--mutate=qd_fixed|qd_err] [--controls]
        [--out=FILE]

Exits 1 unless every criterion holds:
  1. every seed at every cut has at least MIN_ACC accepted fits;
  2. at '16x' each seed's front pole is within POLE_SEED of the planted one, and the median over seeds within
     POLE_MED;
  3. the median chi2/dof of all accepted fits is in [CHI_LO, CHI_HI] (1 when sigma is the noise).
--mutate=qd_fixed sets sigma of every qd row to 1e-16, as before this check, and must exit 1. --mutate=qd_err sets it to
the err alone (2.8e-23 on the delta_kf21 rows) and exits 0 here, not 1: the fits interpolate the five thinned kf21 rows
at the cost of five degrees of freedom, and the planted rows have no block offset to conflict with; it is reported by
--controls and not required to fail. --controls runs the plain check and both mutations (--control_seeds seeds each, 2)
and exits 0 only if the plain check passes and qd_fixed fails.
"""
import json
import statistics
import sys

import mpmath as mp

import sing_core as S
import sing_types as T

args = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), "1") for a in sys.argv[2:] if
            a.startswith("--"))
THIN = {"dd": 120, "qd": 12, "chain_fit": 20}
CUTS = {"16x": dict(Dmin=16.0, drop_runs=("up6",)), "36": dict(Dmin=36.0, drop_runs=())}
SPEC = "pole@-0.061"
FLOOR = 1e-16
MIN_ACC, POLE_SEED, POLE_MED, CHI_LO, CHI_HI = 6, 0.05, 0.02, 0.8, 1.25
SIGMA_EFF = S.sigma_eff


def mutant(mode):
    def sigma(p):
        if p["kind"] != "qd":
            return SIGMA_EFF(p)
        return 1e-16 if mode == "qd_fixed" else p["sigma"]
    return sigma


def planted_points(path, cut, seed):
    kw = dict(kinds=("ladder", "qd", "dd"), thin=THIN, **cut)
    fit, tab = S.load(path, sig="eff", **kw), S.load(path, sig="table", **kw)
    assert [p["D"] for p in fit] == [p["D"] for p in tab]
    noisy = []
    for f, t in zip(fit, tab):
        q = dict(t)
        q["sigma"] = max(t["sigma"], FLOOR) if t["kind"] == "qd" else f["sigma"]
        noisy.append(q)
    out = S.planted(noisy, S.truth_spec(SPEC), seed)
    for q, f in zip(out, fit):
        q["sigma"] = f["sigma"]
    return out


def run(path, seeds, cuts, mode=None):
    S.sigma_eff = mutant(mode) if mode else SIGMA_EFF
    e0 = float(S.E0)
    res, chis = [], []
    for cut in cuts:
        for seed in range(1, seeds + 1):
            pts = planted_points(path, CUTS[cut], seed)
            rows = T.ratscan(pts, [2, 3, 4, 5, 6], 1, verbose=False)
            acc = [r for r in rows if r["acc"]]
            fr = T.front_summary(rows)
            c = [r["chi2"] / r["dof"] for r in acc]
            chis += c
            res.append(dict(cut=cut, seed=seed, n=len(pts), n_acc=len(acc), pole=fr.get("pos"),
                            spread=fr.get("pos_spread"), chi2_dof=statistics.median(c) if c else None))
            print("  cut %-3s seed %d: %3d points, %2d accepted, front pole %s, median chi2/dof %s" % (
                cut, seed, len(pts), len(acc),
                "%+.5f (spread %.1e)" % (fr["pos"], fr["pos_spread"]) if fr["n"] else "-",
                "%.2f" % res[-1]["chi2_dof"] if c else "-"), flush=True)
    S.sigma_eff = SIGMA_EFF
    c1 = all(r["n_acc"] >= MIN_ACC for r in res)
    found = [r["pole"] for r in res if r["cut"] == "16x" and r["pole"] is not None]
    n16 = sum(1 for r in res if r["cut"] == "16x")
    c2 = (len(found) == n16 and all(abs(v - e0) <= POLE_SEED * abs(e0) for v in found) and
          (not found or abs(statistics.median(found) - e0) <= POLE_MED * abs(e0)))
    med = statistics.median(chis) if chis else None
    c3 = med is not None and CHI_LO <= med <= CHI_HI
    print("  1 accepted fits >= %d at every seed: %s" % (MIN_ACC, "PASS" if c1 else "FAIL"))
    print("  2 front pole within %g (each) and %g (median) of %+.3f: %s" % (
        POLE_SEED, POLE_MED, e0, "PASS" if c2 else "FAIL"))
    print("  3 median chi2/dof %s in [%g, %g]: %s" % ("%.2f" % med if chis else "-", CHI_LO, CHI_HI,
                                                      "PASS" if c3 else "FAIL"))
    return c1 and c2 and c3, res


def main():
    path = sys.argv[1]
    seeds = int(args.get("seeds", "6"))
    cuts = args.get("cuts", "16x,36").split(",")
    mp.mp.dps = 80
    if "controls" in args:
        n = int(args.get("control_seeds", "2"))
        ok = True
        for mode, want in ((None, True), ("qd_fixed", False), ("qd_err", None)):
            print("%s (expect %s):" % (mode or "plain", {True: "PASS", False: "FAIL", None: "not required"}[want]),
                  flush=True)
            got, _ = run(path, n, cuts, mode)
            print("  -> %s%s" % ("PASS" if got else "FAIL", "" if want is None else
                                 ", as expected" if got == want else ", NOT AS EXPECTED"))
            ok &= want is None or got == want
        print("controls: %s" % ("PASS" if ok else "FAIL"))
        sys.exit(0 if ok else 1)
    mode = args.get("mutate")
    if mode not in (None, "qd_fixed", "qd_err"):
        sys.exit("--mutate must be qd_fixed or qd_err")
    print("%s, %d seeds, cuts %s%s:" % (SPEC, seeds, ",".join(cuts), ", mutation " + mode if mode else ""), flush=True)
    ok, res = run(path, seeds, cuts, mode)
    print("planted check: %s" % ("PASS" if ok else "FAIL"))
    if "out" in args:
        json.dump(dict(spec=SPEC, mutate=mode, ok=ok, rows=res), open(args["out"], "w"), indent=1)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
