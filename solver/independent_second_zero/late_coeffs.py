"""How many coefficients of S_1 the differential approximants of third_zero.py can use (#1326).

    python3 late_coeffs.py predict <raw clone>/I1326-win2-s1z --csv late_coeffs_predict.csv
    python3 late_coeffs.py planted <raw clone>/I1326-win2-s1z --fit fit_arc.json --csv late_coeffs_planted.csv [--mutate=flat]

predict: the relative error of c_n predicted from c_0..c_(n-1), the median over the second-order approximants of
da_members.  It falls with n while the coefficients are good and rises where their own errors show.
planted: third_zero.py's planted test (arc family, zero at 1.187) with the error the fits report for each sigma_n at
1.20 (fit_info over |sigma_n|, as in coef_err.py) in place of one noise level for all, on ten seeds.  A seed gives an
answer when approximants are admitted at all three nodes; the CSV has the answers, the passes and the largest error of
an answer.  Exit 0 when 22 coefficients pass on nine seeds or more and 26 and 27 on none.  The rule was set after seeds
1 to 10, where 24 and 25 still passed on 3 and 1, and is tested on seeds 11 to 20.  --mutate=flat plants 4e-11, the
largest of those errors, in every coefficient: 26 and 27 pass and the exit code is 1.
"""
import argparse
import contextlib
import csv
import glob
import io
import json
import multiprocessing as mproc
import os
import random
import re
import statistics

import mpmath as mp

import lapl
import planted
import third_zero as tz

NODES = ("1.18", "1.19", "1.20")
SEEDS = range(11, 21)


def sigma_file(folder, w):
    return next(p for p in sorted(glob.glob(os.path.join(folder, f"sigF_w{w}_*.json"))) if "partial" not in p)


def reported_errors(folder, w):
    """the fit's relative error of sigma_1, sigma_2, ..."""
    d = json.load(open(sigma_file(folder, w)))
    line = next(s for s in open(glob.glob(os.path.join(folder, f"w{w}_*.log"))[0]) if s.startswith("k 1: S_1^(1)"))
    s1 = abs(complex(re.search(r"= \(([^)]*)\)", line).group(1).replace(" ", "")))
    return [d["fit_info"][f"{2 * n + 1}_1"][1] / (abs(complex(*d["sigma"][n])) * s1) for n in range(1, len(d["sigma"]))]


def predict_one(task):
    folder, w, nd = task
    mp.mp.dps = lapl.DPS
    c = lapl.laplace_coeffs(tz.as_mpc(tz.read_sigma_str(sigma_file(folder, w))))
    errs = [float(abs(tz.da_extend(c[:nd], kind, deg, nd + 1)[0][nd] / c[nd] - 1)) for kind, deg in tz.da_members(nd) if kind == "da2"]
    return statistics.median(errs)


def cmd_predict(a):
    orders = range(12, 27)
    with mproc.get_context("spawn").Pool(a.procs) as pool:
        got = pool.map(predict_one, [(a.folder, w, n) for n in orders for w in NODES])
    rep = {w: reported_errors(a.folder, w) for w in NODES}
    rows = [[n, *(f"{got[3 * i + j]:.1e}" for j in range(3)), *(f"{rep[w][n - 1]:.0e}" for w in NODES)] for i, n in enumerate(orders)]
    head = ["n", *(f"predicted_{w}" for w in NODES), *(f"fit_error_{w}" for w in NODES)]
    print(*head)
    for r in rows:
        print(*r)
    with open(a.csv, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([head, *rows])
    best = [min(range(len(rows)), key=lambda i: float(rows[i][1 + j])) for j in range(3)]
    print("the prediction is best at n =", *(orders[b] for b in best))
    return 0


def cmd_planted(a):
    prof = reported_errors(a.folder, "1.20")
    if a.mutate == "flat":
        prof = [max(prof)] * len(prof)

    def noisy(s, seed, _):
        r = random.Random(seed)
        return [s[0]] + [x * (1 + mp.mpf(p) * mp.mpc(r.gauss(0, 1), r.gauss(0, 1))) for x, p in zip(s[1:], prof)]
    planted.noisy = noisy
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        tz.main(["planted", "--method", "da", "--family", "arc", "--fit", a.fit, "--x0", "19+0.1j", "--procs", str(a.procs),
                 "--wp", "1.187", "--seeds", ",".join(map(str, SEEDS)), "--ncoef", "22,23,24,25,26,27", "--label", "profile"])
    found = re.findall(r"ncoef (\d+) seed \d+: (?:w\* \S+ \(err (\S+)\))?.*(pass|FAIL)", out.getvalue())
    rows = []
    for n in range(22, 28):
        errs = [abs(float(e)) for k, e, _ in found if int(k) == n and e]
        n_pass = sum(int(k) == n and v == "pass" for k, _, v in found)
        rows.append([n, len(SEEDS), len(errs), n_pass, f"{max(errs):.1e}" if errs else ""])
    head = ["coefficients", "seeds", "answers", "pass", "largest_w_error"]
    for r in [head, *rows]:
        print(*r)
    if not a.mutate:
        with open(a.csv, "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([head, *rows])
    ok = rows[0][3] >= len(SEEDS) - 1 and not (rows[4][3] or rows[5][3])
    print("PASS" if ok else "FAIL: 22 coefficients do not hold, or 26 or 27 do")
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["predict", "planted"])
    ap.add_argument("folder")
    ap.add_argument("--fit")
    ap.add_argument("--csv")
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--mutate", choices=["flat"])
    a = ap.parse_args()
    raise SystemExit(cmd_predict(a) if a.cmd == "predict" else cmd_planted(a))
