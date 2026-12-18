"""The readings of the held re-solve on three grids (issue #1023, notes/RT_FORMULATION.md 14.1.1), from the stored
records and logs of raw I1023-mac, by the bars written before the runs.

    python3 solver/rt/rt_held_grids.py RAW_ROOT [--mutate=noise]

RAW_ROOT is a checkout of the raw-data repository with I1023-mac/ and I1006-win/. Per grid it prints the floor phi_N,
the offset runs' max|G| and holds, the map's gains and their noise nu_N, the scaling ratio and the grid's reading, then
the gains by rank across the grids (the map's and rt_xcount's), the truncation scale tau_N and the reading across the
grids. The four-hold context of a grid with d_N != 4 is printed beside it and changes no reading.
--mutate=noise multiplies every nu_N by 1e6. That must turn every ISOLATED reading into SET or UNDECIDED, and the run
then exits 1, as a control must; it exits 0 if an ISOLATED reading is left.
"""
import os
import re
import sys
import json
import argparse

G = "I1023-mac/grids"


def records(path):
    out = {}
    for line in open(path):
        r = json.loads(line)
        out[r["tag"]] = r
    return out


def map_log(path):
    txt = open(path).read()
    gains = [float(v) for v in re.search(r"gains of R\^T A[^:]*: (.*)", txt).group(1).split(", ")]
    noise = float(re.search(r"noise of the gains .* = ([0-9.e+-]+)", txt).group(1))
    pred = re.findall(r"predict (\S+): .*Phi ([0-9.e+-]+), Phi_pred ([0-9.e+-]+), ratio ([0-9.]+)", txt)
    return gains, noise, {t: (float(a), float(b), float(c)) for t, a, b, c in pred}


def tau(path):
    m = re.search(r"N' 201 \(K 0\): max\|F\| ([0-9.e+-]+)", open(path).read())
    return float(m.group(1)) if m else None


def amax(v):
    return max(abs(x) for x in v) if isinstance(v, list) else abs(v)


def grid_reading(N, recs, tags, h0, scale, mlog, mutate, log):
    phi = max(recs[h0]["phi"], recs[h0]["G"])
    gains, nu, _ = map_log(mlog)
    if mutate == "noise":
        nu *= 1e6
    ok_b2 = all(recs[t]["G"] <= 1e3 * phi and recs[t]["hold_rel"] <= 1e-6 for t in tags + ([scale] if scale else []))
    ratio = recs[scale]["phi"] / recs[tags[0]]["phi"] if scale else None
    if phi > 1e-50 or not ok_b2:
        rd = "UNDECIDED"
    elif min(gains) <= 10 * nu:
        rd = f"SET ({sum(g <= 10 * nu for g in gains)} null)"
    elif min(gains) >= 100 * nu and (ratio is None or 9 <= ratio <= 11):
        rd = "ISOLATED"
    else:
        rd = "UNDECIDED"
    log(f"  32x{N}: floor phi {phi:.3e} (B1 <= 1e-50: {phi <= 1e-50}); offsets max|G| "
        f"{max(recs[t]['G'] for t in tags):.2e}, holds {max(recs[t]['hold_rel'] for t in tags):.1e} (B2: {ok_b2}); "
        f"gains {', '.join(f'{g:.3e}' for g in gains)}, noise {nu:.1e}, min gain / noise {min(gains) / nu:.0f}"
        + (f"; scaling {ratio:.7f}" if ratio else "") + f": {rd}")
    return rd, gains, nu


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("raw_root")
    ap.add_argument("--mutate", default=None, choices=["noise"])
    a = ap.parse_args()
    os.chdir(a.raw_root)
    R = records(f"{G}/runs/runs.jsonl")
    R0 = records("I1023-mac/runs/runs.jsonl")
    xc = {101: json.load(open(f"{G}/x/X_101.json")), 121: json.load(open(f"{G}/x/T1_c24_first12.json")),
          141: json.load(open(f"{G}/x/X_141.json"))}
    d = {N: xc[N]["d"] for N in xc}
    print("deep counts (rt_xcount, 12 starts): " + ", ".join(f"32x{N} d {d[N]} gap {xc[N]['gap']:.1e}" for N in xc))
    readings, gmap = {}, {}
    print("per grid, by the bars:")
    for N in (101, 141):
        tags = [f"H{N}_P{k}" for k in range(d[N])]
        readings[N], gmap[N], _ = grid_reading(N, R, tags, f"H0_{N}", f"H{N}_P0_16", f"{G}/logs/map_{N}.log", a.mutate,
                                               print)
    # 32 x 121: the stored map, the fresh H0, the fresh q runs and their prediction, the unfolding control
    g121, nu121, pred = map_log(f"{G}/logs/map_121.log")
    if a.mutate == "noise":
        nu121 *= 1e6
    phi = max(R["H0_121"]["phi"], R["H0_121"]["G"])
    same = abs(R["H0_121"]["phi"] / 2.508373e-56 - 1) <= 5e-7
    qok = True
    for k in (0, 1):
        lo, hi = R[f"H121_q{k}_3e-17"], R[f"H121_q{k}_3e-16"]
        rt = hi["phi"] / lo["phi"]
        pr = [pred[f"H121_q{k}_{dd}"][2] for dd in ("3e-17", "3e-16")]
        okk = (lo["G"] <= 1e3 * phi and hi["G"] <= 1e3 * phi and 9 <= rt <= 11 and lo["phi"] >= 1e4 * phi
               and all(abs(p - 1) <= 0.02 for p in pr) and max(lo["hold_rel"], hi["hold_rel"]) <= 1e-6)
        qok &= okk
        print(f"  32x121 q{k}: Phi(3e-17) {lo['phi']:.6e} ({lo['phi'] / phi:.1e} x floor), Phi(3e-16) {hi['phi']:.6e}, "
              f"ratio {rt:.7f}, Phi / map's prediction {pr[0]:.6f}, {pr[1]:.6f}, max|G| {max(lo['G'], hi['G']):.2e}: "
              f"{'met' if okk else 'not met'}")
    setq = any(R[f"H121_q{k}_3e-17"]["phi"] <= 1e2 * phi for k in (0, 1))
    rd121 = "SET" if setq else ("ISOLATED" if qok and min(g121) >= 100 * nu121 else "UNDECIDED")
    print(f"  32x121: fresh H0 phi {R['H0_121']['phi']:.6e} (equal to H0q's 2.508373e-56 to seven digits: {same}); "
          f"floor {phi:.3e}; stored map's gains {', '.join(f'{g:.3e}' for g in g121)}, noise {nu121:.1e}: {rd121}")
    readings[121], gmap[121] = rd121, g121
    gs, nus, _ = map_log(f"{G}/logs/map_121_seed1024.log")
    fac = [max(x / y, y / x) for x, y in zip(sorted(gs, reverse=True), sorted(g121, reverse=True))]
    seed_ok = max(fac) < 10
    print(f"  unfolding control, seed 1024: gains {', '.join(f'{g:.3e}' for g in gs)}, noise {nus:.1e}; factors to "
          f"seed 1023's {', '.join(f'{f:.2f}' for f in fac)} (each < 10: {seed_ok})")
    ctx = {}
    for N in (101, 141):
        if d[N] != 4 and os.path.exists(f"{G}/logs/map4_{N}.log"):
            gq, nq, _ = map_log(f"{G}/logs/map4_{N}.log")
            ctx[N] = gq
            print(f"  context 32x{N}, four holds: gains {', '.join(f'{g:.3e}' for g in gq)}, noise {nq:.1e}, "
                  f"min gain / noise {min(gq) / nq:.0f}")
    taus = {N: tau(f"{G}/logs/tau_{N}.log") for N in (101, 121, 141)}
    print("truncation scale tau_N (max|F| on 32x201): " + ", ".join(f"32x{N} {taus[N]:.2e}" if taus[N] else
                                                                     f"32x{N} missing" for N in taus))
    print("by rank, the map's gains (four holds; the context where d_N != 4) and rt_xcount's estimates:")
    four = {N: (gmap[N] if d[N] == 4 else ctx.get(N)) for N in (101, 121, 141)}
    for k in range(4):
        row = []
        for N in (101, 121, 141):
            gm = sorted(four[N], reverse=True)[k] if four[N] else float("nan")
            ge = sorted(xc[N]["gain_estimate"])[3 - k] if len(xc[N]["gain_estimate"]) > 3 - k else float("nan")
            row.append(f"32x{N} map {gm:.2e} estimate {ge:.2e}")
        print(f"  g{k + 1}: " + "; ".join(row))
    for (N1, N2) in ((101, 121), (121, 141)):
        T = taus[N1] / taus[N2] if taus[N1] and taus[N2] else float("nan")
        rm = [sorted(four[N1], reverse=True)[k] / sorted(four[N2], reverse=True)[k] for k in range(4)] \
            if four[N1] and four[N2] else []
        re_ = [sorted(xc[N1]["gain_estimate"])[3 - k] / sorted(xc[N2]["gain_estimate"])[3 - k] for k in range(4)]
        print(f"  step 32x{N1} -> 32x{N2}: T = tau ratio {T:.2e}; map gain ratios "
              + ", ".join(f"{v:.2e}" for v in rm) + "; estimate ratios " + ", ".join(f"{v:.2e}" for v in re_))
    if any(d[N] != 4 for N in d):
        cross = "UNDECIDED (a grid with d_N != 4)"
    elif not seed_ok or any(readings[N] == "UNDECIDED" for N in readings):
        cross = "UNDECIDED"
    else:
        raise NotImplementedError("the rule by the gains' moves is written for d_N = 4 on every grid")
    print(f"reading across the grids, by the bars: {cross}")
    print("readings per grid: " + ", ".join(f"32x{N} {readings[N]}" for N in (101, 121, 141)))
    if a.mutate == "noise":
        bad = [N for N in readings if readings[N] == "ISOLATED"]
        print(f"--mutate=noise: ISOLATED readings left {bad}: " + ("none, FAIL as a control must" if not bad else
                                                                   "the control did not fire"))
        return 1 if not bad else 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
