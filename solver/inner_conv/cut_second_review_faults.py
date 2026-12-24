#!/usr/bin/env python3
"""cut_second_review_faults.py: faulty copies of nk_cut_second.py, one fault each, and what catches them.

    python3 cut_second_review_faults.py --work WORKDIR --fresh DIR [--procs 3] [--only NAME,NAME]

DIR holds centre_M3.json and centre_M9.json (the output of `nk_cut_second.py table --dir DIR`).  For each fault it writes
WORKDIR/<name>/nk_cut_second.py (the program with one text replaced; the replacement must match exactly once) and runs
  program   verify --centre centre_M9.json --probe 3                 (exit 1: the program itself or its probe catches it)
  compare   table --Ms 3,9, then nk_cut_second_compare.py on that CSV   (exit 1: the comparison with the first program catches it)
  own       cut_second_review_check.py y0, original and columns on M = 9 with CUT_SECOND_DIR set to the copy
and writes WORKDIR/faults.json and a table.  A fault that nothing catches is listed with the size of its effect
(Z, Y0, r_max against the unfaulted run).  Exit 0 when the unfaulted copy passes everything and the table is written.
"""
import argparse, json, os, re, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable

# name, function, old text, new text, what it does
FAULTS = [
    ("none", "-", None, None, "the program unchanged"),
    ("w_block_c", "Bounds.columns", "Wc[inC] = s.kin * s.v[B.nY:-1]", "Wc[inC] = s.v[B.nY:-1]", "block c rows of a window column weighted without kappa_in"),
    ("w_block_Y", "Bounds.columns", "WY[inY] = s.v[:B.nY]", "WY[inY] = 1.0", "block Y rows of a window column weighted 1 instead of the column sums of |A_B|"),
    ("win_edge", "Bounds.columns", "inY, inC = rY[0] <= s.JB, rC[0] <= s.JB", "inY, inC = rY[0] < s.JB, rC[0] < s.JB", "the last block power counted as tail"),
    ("rows_short", "Bounds.columns", "R = Jw + 2 * s.JB + 1", "R = Jw + s.JB + 1", "rows of the path sums stop J powers early"),
    ("omega_tail", "Bounds.bounds_Z", "tailw = Gw[~inB].sum() * INF", "tailw = Gw[~inB].sum() * INF * 0.5", "tail of the omega column halved"),
    ("omega_col", "Centre.exact", "Gw = dal * P2 + al * cZp", "Gw = dal * P2", "omega column without the B' term"),
    ("K_ww", "Bounds.K", "(a2 * b + 2 * a1 * b1 + a * b2) * cm ** 2 * Ym]", "(a2 * b + a1 * b1 + a * b2) * cm ** 2 * Ym]", "K's (omega, omega) pair: the cross term 2 A'B' counted once"),
    ("K_cw", "Bounds.K", "2 * (a1 * b + a * b1) * cm * Ym / kmin,", "(a1 * b + a * b1) * cm * Ym / kmin,", "K's (c, omega) pair halved"),
    ("K_gamma", "Bounds.K", "g = 1 / (1 - r / w)", "g = 1.0", "no gamma: A, B taken at the center's omega"),
    ("Aop_one", "Bounds.radii", "s.Aop() * s.K(r) * r * r", "s.K(r) * r * r", "the norm of A left out of Z2"),
    ("INF_one", "INF", "INF = 1 + 1e-9", "INF = 1.0", "no cover for the rounding of sums of nonnegative floats"),
    ("gam_quarter", "gam", "return 4 * n * U / (1 - 4 * n * U)", "return n * U / (1 - n * U)", "rounding constant 4 (complex arithmetic) dropped"),
    ("orig_exp", "Bounds.original", "np.exp(rho * (s.nY_ + x) ** 2 / 4)", "1.0", "no exp(rho |Y|^2 / 4) in the radius without c"),
    ("orig_Fc", "Bounds.original", 'Fc = upper(s.e["Fc"]).sum() * INF', "Fc = 0.0", "F_c(x) left out of the radius without c"),
    ("y0_tail", "Bounds.y0", "FY[s.JB + 1:].sum()", "FY[s.JB + 1:2 * s.JB + 1].sum()", "rows of F_Y above 2J left out of Y0"),
    ("y0_cw", "Bounds.y0", "(s.v[B.nY:-1] * s.kin * inC).sum()", "(s.v[B.nY:-1] * inC).sum()", "kappa_in left out of the c rows of Y0"),
    ("v_rows", "Bounds.__init__", "s.v = np.abs(s.Aw).sum(0) * INF", "s.v = np.abs(s.Aw).sum(1) * INF", "row sums of |A_B| instead of column sums"),
    ("far_Y2", "Bounds.bounds_Z", "+ 0.5 * rho * kf * nc * nY / (Jw + 2)) * INF", "+ 0.0 * rho * kf * nc * nY / (Jw + 2)) * INF", "the c-row term of the far Y column dropped"),
    ("cut_E", "Operands.__init__", "E = grid(0, max(rC[0].max() - 1, 0), M + 1, 0)", "E = grid(0, max(rC[0].max() - 1, 0), M - 1, 0)", "harmonic cut of [Y e] one step early in the matrices"),
    ("cut_c_exact", "Centre.exact", "Y2i = cutc(conv_int(s.Y, s.Y), M - 1 if mutate == \"early\" else M + 1)", "Y2i = cutc(conv_int(s.Y, s.Y), M if mutate == \"early\" else M)", "[YY] cut to M instead of M + 1 in the residual"),
    ("beta_rho", "Operands.__init__", "s.be = f(2 * I[0] / (2 * I[0] + 1j * I[1] * w) / rho)", "s.be = f(2 * I[0] / (2 * I[0] + 1j * I[1] * w) / rho * 1.01)", "B's factor 1 % too large in the matrices (the residual keeps its own)"),
    ("pw_C", "Operands.__init__", "s.pw = np.where(rC[0] >= 1, rho / np.maximum(rC[0], 1), 0)", "s.pw = np.where(rC[0] >= 1, rho / (np.maximum(rC[0], 1) + 1), 0)", "the operator C divides by p + 1 instead of p in the matrices"),
    ("far_j_Y", "Bounds.bounds_Z", "farj_Y = (nc * nc / (rho * (2 * Jw + 1))", "farj_Y = (nc * nc / (rho * (2 * Jw + 3))", "far Y column: A taken at row Jw + 1 instead of Jw"),
    ("upper_rad", "upper", "return m + float(z.real.rad()) + float(z.imag.rad())", "return m", "radius of the ball left out of its upper bound"),
    ("radii_w", "Bounds.radii", "if r < s.w / 2 and", "if r < s.w * 100 and", "ball allowed past omega / 2 (gamma blows up)"),
    ("Fc_row", "Centre.exact", "for p in range(1, Gc.shape[0]): Gc[p] = Y2c[p - 1] * rho / p / 4", "for p in range(1, Gc.shape[0] - 1): Gc[p] = Y2c[p - 1] * rho / p / 4", "the last row of the c residual left out"),
]


def run(cmd, env=None, cwd=None, timeout=3600):
    t = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=cwd, timeout=timeout)
    return p.returncode, p.stdout + p.stderr, time.time() - t


def one(f, work, fresh, own_checks):
    name, fn, old, new, what = f
    d = os.path.join(work, name); os.makedirs(os.path.join(d, "data"), exist_ok=True)
    src = open(os.path.join(HERE, "nk_cut_second.py")).read()
    if old is not None:
        assert src.count(old) == 1, (name, src.count(old))
        src = src.replace(old, new)
    open(os.path.join(d, "nk_cut_second.py"), "w").write(src)
    for fn_ in ("nk_cut_second_compare.py",): shutil.copy(os.path.join(HERE, fn_), d)
    for fn_ in ("trunc_cut.csv", "theorem_A_frequencies.csv"):
        t = os.path.join(d, "data", fn_)
        if not os.path.exists(t): shutil.copy(os.path.join(HERE, "data", fn_), t)
    for M in (3, 9): shutil.copy(os.path.join(fresh, f"centre_M{M}.json"), d)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", CUT_SECOND_DIR=d)
    res = dict(name=name, function=fn, what=what, old=old, new=new)
    nice = ["nice", "-n", "10", PY]
    rc, out, sec = run(nice + [os.path.join(d, "nk_cut_second.py"), "verify", "--centre", os.path.join(d, "centre_M9.json"), "--probe", "3", "--out", os.path.join(d, "verify_M9.json")], env, d)
    res["program_exit"] = rc; res["program_seconds"] = sec
    for key, pat in (("closes", r"CLOSES"), ("not_closed", r"does NOT close"), ("probe_fail", r"PROBE FAIL")):
        res[key] = len(re.findall(pat, out))
    m = re.search(r"\n  Z\s+([0-9.]+)", out); res["Z"] = float(m.group(1)) if m else None
    m = re.search(r"Y0 ([0-9.e+-]+)", out); res["Y0"] = float(m.group(1)) if m else None
    m = re.search(r"no other within ([0-9.e+-]+)", out); res["r_max"] = float(m.group(1)) if m else None
    m = re.search(r"unique within \|Y - Ybar\|_1 \+ \|omega - wbar\| <= ([0-9.e+-]+)", out); res["r_orig"] = float(m.group(1)) if m else None
    res["program_tail"] = [l for l in out.splitlines() if "PROBE FAIL" in l][:3]
    # comparison with the first program
    csv_path = os.path.join(d, "data", "nk_cut_second.csv")
    rc, out2, sec = run(nice + [os.path.join(d, "nk_cut_second.py"), "table", "--Ms", "3,9", "--dir", d, "--csv", csv_path], env, d)
    res["table_exit"] = rc
    rc, out3, _ = run(nice + [os.path.join(d, "nk_cut_second_compare.py")], env, d)
    res["compare_exit"] = rc; res["compare_tail"] = out3.strip().splitlines()[-1:]
    if own_checks:
        chk = os.path.join(HERE, "cut_second_review_check.py")
        for cmd in ("y0", "original", "columns"):
            rc, out4, sec = run(nice + [chk, cmd, "--centre", os.path.join(d, "centre_M9.json")], env, d)
            res[f"own_{cmd}_exit"] = rc; res[f"own_{cmd}_tail"] = out4.strip().splitlines()[-2:]
    json.dump(res, open(os.path.join(d, "result.json"), "w"), indent=1)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--work", required=True); ap.add_argument("--fresh", required=True); ap.add_argument("--procs", type=int, default=3)
    ap.add_argument("--only", default=None); ap.add_argument("--no-own", action="store_true")
    a = ap.parse_args(); os.makedirs(a.work, exist_ok=True)
    faults = [f for f in FAULTS if not a.only or f[0] in a.only.split(",")]
    with ThreadPoolExecutor(a.procs) as ex:
        results = list(ex.map(lambda f: one(f, a.work, a.fresh, not a.no_own), faults))
    json.dump(results, open(os.path.join(a.work, "faults.json"), "w"), indent=1)
    base = next((r for r in results if r["name"] == "none"), None)
    print(f"{'fault':12s} {'program':8s} {'compare':8s} {'y0':4s} {'orig':4s} {'cols':4s}  Z        Y0         r_max      r_orig")
    for r in results:
        g = lambda k: ("-" if k not in r else ("CATCH" if r[k] else "pass"))
        pr = "CATCH" if r["program_exit"] else "pass"; cm = "CATCH" if (r["compare_exit"] or r["table_exit"]) else "pass"
        print(f"{r['name']:12s} {pr:8s} {cm:8s} {g('own_y0_exit'):5s} {g('own_original_exit'):5s} {g('own_columns_exit'):5s} {r['Z']} {r['Y0']} {r['r_max']} {r['r_orig']}")
    return 0 if base and base["program_exit"] == 0 and base["compare_exit"] == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
