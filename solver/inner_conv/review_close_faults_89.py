#!/usr/bin/env python3
"""review_close_faults_89.py: planted faults in copies of the reviewed code, and which of its checks see them (#89).

    review_close_faults_89.py --raw=RAWDIR --work=WORKDIR --csv=OUT.csv [--only=F01,F05] [--procs=3] [--list]

Writes data/review_close_faults_89.csv (from solver/inner_conv):
    python3 review_close_faults_89.py --raw=RAWDIR --work=WORKDIR --csv=data/review_close_faults_89.csv

RAWDIR is a clone of choptuik-large-d-raw with I89-macm3, I361-box-second-macm3 and I361-box-lower-macm3. For each fault the
script copies solver/inner_conv of this checkout into WORKDIR/<fault>/ (the reviewed files are not edited), applies the
fault by exact string replacement (it must match once), and runs

    cc_self    c_change_89.py --selftest
    pt_self    nk_box_second_point.py --selftest
    real       nk_box_second_point.py --run=RAW/I89-macm3 --box=... --out=scratch.csv   (the verdicts at the four D)
    cli        c_change_89.py CENTRE RECORD at D = 300 (or the faulty arguments of the fault)

and writes one row per fault: the exit code of each, and how many cells of the scratch CSV differ from the stored
data/nk_box_second_point.csv (a changed digit is not a failed verdict). 0 is a pass, 1 a fail (the fault was seen).
A fault no check sees is the finding. The fault-free copy is the row BASE and must give 0, 0, 0, 0, 0 cells.
Needs python-flint and numpy; the real run takes 20 s and cc_self about 3 minutes."""
import argparse
import csv
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))

CC, PT = "c_change_89.py", "nk_box_second_point.py"
# name, file, [(old, new)], what, extra cli args (None: the usual centre and record at D = 300)
FAULTS = [
    ("F01", CC, [('nY, nZ = cn["Y"], cn["Z"] + exact(eps["Z"])', 'nY, nZ = cn["Y"], cn["Z"]'),
                 ('nE=cn["E"] + exact(eps["E"]), nc=cn["c"] + exact(eps["c"])', 'nE=cn["E"], nc=cn["c"]')],
     "a dropped tail: the record's tails of Z, E and c left out of the norms", None),
    ("F02", CC, [("mu_tot += abs(int(mus[i % n])) * v", "mu_tot += v")],
     "a norm without its weight: the |mu| weight of the norm of Y left out", None),
    ("F03", CC, [("(rho * ee / 2).expm1()", "(rho * ee / 4).expm1()")],
     "a factor 1/2: the exponent of the change of c is rho e / 4", None),
    ("F04", CC, [("e * rho * z * (2 * nZ + z))) / 2", "e * rho * z * (2 * nZ + z))) / 4")],
     "a factor 1/2: the row of dP divided by 4", None),
    ("F05", CC, [("if isinstance(x, Fraction): return arb(fmpq(x.numerator, x.denominator))", "if isinstance(x, Fraction): return arb(float(x))")],
     "float in place of ball: an exact fraction read as a double", None),
    ("F06", CC, [], "a center from another D: the D = 1000 center with the D = 300 record", ("e_1000.json.gz", "300")),
    ("F07", CC, [], "r from the other record: the D = 1000 record's r_max (1.5e-10) at D = 300", ("e_300.json.gz", "300", "--r=1.5398e-10")),
    ("F08", PT, [('return Y, Fraction(d["omega"]), Fraction(d["rho"])', 'return Y, -Fraction(d["omega"]), Fraction(d["rho"])')],
     "a sign of omega: nk_point's omega read with the wrong sign", None),
    ("F09", CC, [("e1=e / (1 - e)", "e1=e")], "e1 = e/(1-e) taken as e", None),
    ("F10", CC, [('m = n["nc"] + a', 'm = n["nc"]')], "the bound m of |c| without the change a", None),
    ("F11", PT, [("rt, ru = Fraction(tr) * Fraction(1006, 1000), Fraction(tr) / Fraction(1006, 1000)", "rt = ru = Fraction(tr) * 100")],
     "nk_point's r read 100 times too large", None),
    ("F12", PT, [("d = distance(Y, w, rho, Yt, wt, rhot, rho, packed=True)", "d = distance(Y, w, rho, Yt, wt, rhot, rho, packed=False)")],
     "pack() slack left out at the call", None),
    ("F13", PT, [("PACK_DROP = Fraction(1, 10 ** 40)", "PACK_DROP = Fraction(0)")], "the drop of pack() set to 0", None),
    ("F14", PT, [("positions = (top + 1) * (max(abs(m) for _, m in (*a, *b)) + 1)", "positions = (top + 1) * (max(abs(m) for _, m in (*a, *b)) + 1) // 4")],
     "the count of dropped positions divided by 4", None),
    ("F15", PT, [("ONE = 1 << nb.S", "ONE = 1 << (nb.S + 1)")], "the scale of the stored integers 2 times too large", None),
    ("F16", PT, [('arb(0, rec["rmin"])', 'arb(0, rec["rmin"] / 1000)')], "the radius of Delta 1000 times too small", None),
    ("F17", PT, [('rec["rmax"], "cone" if mutate == "cone" else None)', 'rec["rmin"] / 1000, "cone" if mutate == "cone" else None)')],
     "the radius of the change of c 1000 times smaller than r_min", None),
    ("F18", CC, [('t = rows(v, r / 100 if mut == "strict_r" else r, n, mc, mut)', "t = rows(v, r / 100, n, mc, mut)")],
     "the strict check of the vector at r/100", None),
    ("F19", CC, [("e2 = p * (1 + e1 * rho * nE) + e1 * rho * ee * (nP + p + 2 * nE) + e1 * rho * ee * ee",
                  "e2 = p * (1 + e1 * rho * nE) + e1 * rho * ee * (nP + p + 2 * nE)")],
     "the quadratic term of the row of dE dropped", None),
    ("F20", CC, [("mc = column_c(n, n[\"mY\"])\n    res = verified", "mc = column_c(n, n[\"mY\"]) / 100\n    res = verified")],
     "the column bound of |mu c| 100 times smaller", None),
    ("F21", PT, [('return e * (m * Fraction(1, 2) if FAULT == "c05" else m) ** 2 < rho', "return False")],
     "cone_holds (e m^2 < rho in exact fractions) always false", None),
    ("F22", CC, [('return t if mut == "strict" or all(t[i] < v[i] for i in range(4)) else None', "return t")],
     "the strict test of the vector accepts every vector", None),
]


def prep(work, name):
    d = os.path.join(work, name)
    shutil.rmtree(d, ignore_errors=True)
    dst = os.path.join(d, "solver", "inner_conv")
    shutil.copytree(HERE, dst, ignore=shutil.ignore_patterns("__pycache__", "*.csv"))
    os.makedirs(os.path.join(dst, "data"), exist_ok=True)
    os.symlink(os.path.join(REPO, "hp"), os.path.join(d, "hp"))
    return dst


def apply(dst, fname, edits):
    path = os.path.join(dst, fname)
    s = open(path).read()
    for old, new in edits:
        assert s.count(old) == 1, f"{fname}: {old!r} matches {s.count(old)} times"
        s = s.replace(old, new)
    open(path, "w").write(s)


def run(dst, args, timeout=1500):
    p = subprocess.run(["nice", "-n", "10", sys.executable, *args], cwd=dst, capture_output=True, text=True,
                       timeout=timeout, env=dict(os.environ, PYTHONPATH=dst, OPENBLAS_NUM_THREADS="1"))
    return p.returncode, p.stdout + p.stderr


def csv_cells(a, b):
    ra, rb = list(csv.reader(open(a))), list(csv.reader(open(b)))
    if len(ra) != len(rb): return -1
    return sum(x != y for r, s in zip(ra, rb) for x, y in zip(r, s))


def one(cfg, fault):
    name, fname, edits, what, extra = fault
    dst = prep(cfg.work, name)
    if edits: apply(dst, fname, edits)
    raw = os.path.abspath(cfg.raw)
    m3 = os.path.join(raw, "I89-macm3")
    lo = os.path.join(raw, "I361-box-lower-macm3")
    box = ",".join([f"{raw}/I361-box-second-macm3/centre.json.gz:{lo}/box_r0:4", f"{lo}/centre_r1.json.gz:{lo}/box_r1:7",
                    f"{lo}/centre_r2b.json.gz:{lo}/box_r2b:17", f"{lo}/centre_r3b.json.gz:{lo}/box_r3b:4"])
    scratch = os.path.join(dst, "scratch.csv")
    res = {}
    res["cc_self"], _ = run(dst, [CC, "--selftest"])
    res["pt_self"], _ = run(dst, [PT, "--selftest"])
    res["real"], out = run(dst, [PT, f"--run={m3}", f"--box={box}", f"--out={scratch}"])
    res["cells"] = csv_cells(scratch, os.path.join(HERE, "data", "nk_box_second_point.csv")) if os.path.exists(scratch) else -1
    c, D = (extra[0], extra[1]) if extra else ("e_300.json.gz", "300")
    more = [a for a in (extra or ())[2:]]
    res["cli"], _ = run(dst, [CC, f"{m3}/centre/{c}", f"{m3}/box/{D}/interval_0_of_1.json", *more])
    open(os.path.join(dst, "real.out"), "w").write(out)
    return [name, what, res["cc_self"], res["pt_self"], res["real"], res["cells"], res["cli"]]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--raw")
    ap.add_argument("--work")
    ap.add_argument("--csv")
    ap.add_argument("--only")
    ap.add_argument("--procs", type=int, default=3)
    ap.add_argument("--list", action="store_true")
    cfg = ap.parse_args()
    faults = FAULTS if not cfg.only else [f for f in FAULTS if f[0] in cfg.only.split(",")]
    if cfg.list:
        for f in FAULTS: print(f[0], f[1], f[3])
        return 0
    base = ("BASE", CC, [], "no fault", None)
    todo = [base, *faults]
    with ThreadPoolExecutor(cfg.procs) as ex:
        rows = list(ex.map(lambda f: one(cfg, f), todo))
    hdr = ["fault", "what", "cc_selftest", "pt_selftest", "real_run", "csv_cells_changed", "c_change_cli"]
    with open(cfg.csv, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(hdr)
        w.writerows(rows)
    for r in rows: print(*r, sep=" | ")
    b = rows[0]
    ok = b[2:5] == [0, 0, 0] and b[5] == 0 and b[6] == 0
    print("the fault-free copy passes everything:", ok)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
