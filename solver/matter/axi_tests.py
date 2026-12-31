"""Tests of the axisymmetric null-cone program (solver/matter/axi_collapse) at D = 4 and D = 3.8 (#1335).

    python3 axi_tests.py BIN            run all, write solver/matter/data/axi_step2.csv, exit 1 with a FAIL line
    python3 axi_tests.py BIN --check    run all and compare with the stored table instead of writing it
    python3 axi_tests.py BIN --mutate=shear|laplacian|twist     leave one source term out: the order test must fail
    python3 axi_tests.py BIN --mutate=weight                    Legendre weight: the flat-space test must fail at D 3.8
    python3 axi_tests.py BIN --mutate=seed                      an l = 2 part of 1e-6: the round-data test must fail
    python3 axi_tests.py BIN --mutate=centered|nofilter         centered stencils for every degree, or no filter at
                                                                the center: the spectral test must blow up

BIN is the built axi_collapse.  Up to 8 processes (--procs N).
"""
import csv
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = os.path.join(HERE, "data", "axi_step2.csv")  # solver/matter/data/axi_step2.csv
DIMS = (2.0, 1.8)


def run(binary, *args):
    out = subprocess.run([binary, *map(str, args)], capture_output=True, text=True, check=True).stdout
    words = out.split()
    if args[0] == "run":
        return {line.split()[0]: line.split()[1:] for line in out.splitlines()}
    return {k: float(v) for k, v in zip(words[::2], words[1::2])}


def order(coarse, fine):
    return math.log2(coarse / fine) if fine > 0 and coarse > 0 else float("nan")


def main():
    binary = sys.argv[1]
    mutate = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
    procs = int(sys.argv[sys.argv.index("--procs") + 1]) if "--procs" in sys.argv else 4
    assert mutate in ("", "shear", "laplacian", "twist", "weight", "seed", "centered", "nofilter"), mutate
    drop = ["--drop", mutate] if mutate in ("shear", "laplacian", "twist") else []
    weight = ["--weight", "legendre"] if mutate == "weight" else []
    center = {"centered": ["--centered", 100], "nofilter": ["--keep", 1e9]}.get(mutate, [])

    jobs = {}
    for n in DIMS:
        for nr in (40, 80, 160):
            jobs["mms", n, nr, 5, 0] = ["mms", "--n", n, "--nl", 5, "--m", 8, "--nr", nr, "--eps", 0, "--amp", 0.02] + drop
        for nl in (2, 3, 4, 5, 6):
            jobs["spectral", n, 160, nl, 0] = ["mms", "--n", n, "--nl", nl, "--m", 10, "--nr", 160, "--eps", 0.3,
                                               "--amp", 0.02] + drop + center
        for l in (0, 2, 4):
            for nr in (80, 160):
                jobs["flat", n, nr, 3, l] = ["flat", "--n", n, "--nl", 3, "--m", 5, "--l", l, "--nr", nr] + weight
        for field, l in (("f", 2), ("f", 4), ("psi", 2), ("psi", 4), ("f", 8), ("psi", 8)):
            for nr in (100, 200):
                jobs["wave_" + field, n, nr, 5, l] = ["wave", "--n", n, "--nl", 5, "--m", 8, "--nr", nr, "--field", field,
                                                      "--l", l, "--umax", 6]
    eps = 1e-6 if mutate == "seed" else 0
    jobs["round", 2.0, 0, 3, 0] = ["run", "--n", 2, "--nl", 3, "--m", 5, "--p", 0.2, "--eps", eps, "--per", 30]

    def one(key):
        args = jobs[key]
        if key[0].startswith("wave"):
            out = subprocess.run([binary, *map(str, args)], capture_output=True, text=True, check=True).stdout
            last = out.splitlines()[-1].split()
            return {"u": float(last[1]), "at": [float(x) for x in last[5:]]}
        return run(binary, *args)

    with ThreadPoolExecutor(procs) as pool:
        res = dict(zip(jobs, pool.map(one, jobs)))

    rows, failed = [], []

    def note(test, n, nr, nl, l, quantity, value):
        rows.append([test, f"{n:g}", nr, nl, l, quantity, f"{value:.3e}"])

    def check(label, ok, detail):
        print(f"{'ok  ' if ok else 'FAIL'} {label}: {detail}", flush=True)
        if not ok:
            failed.append(label)

    for n in DIMS:
        d = f"D {n + 2:g}"
        for q in ("psi", "f", "gam", "b", "B"):
            e = [res["mms", n, nr, 5, 0][q] for nr in (40, 80, 160)]
            for nr, v in zip((40, 80, 160), e):
                note("manufactured", n, nr, 5, "", q, v)
            if q in ("b", "B"):
                # these reach the error that the time step leaves at the center node
                check(f"{d} manufactured {q}", e[2] < 2e-7 and e[0] / e[2] > 50, "errors %.1e %.1e %.1e" % tuple(e))
            else:
                p = order(e[1], e[2])
                check(f"{d} manufactured {q}", p > 3.5, "errors %.1e %.1e %.1e, order %.2f" % (*e, p))
        e = [res["spectral", n, 160, nl, 0]["psi"] for nl in (2, 3, 4, 5, 6)]
        for nl, v in zip((2, 3, 4, 5, 6), e):
            note("spectral", n, 160, nl, "", "psi", v)
        ratios = [a / b for a, b in zip(e, e[1:])]
        check(f"{d} spectral convergence in l", min(ratios) > 5, "each degree divides the error by " +
              " ".join(f"{x:.0f}" for x in ratios))
        for l in (0, 2, 4):
            a, b = res["flat", n, 80, 3, l], res["flat", n, 160, 3, l]
            for nr, r in ((80, a), (160, b)):
                note("flat", n, nr, 3, l, "rel", r["rel"])
                note("flat", n, nr, 3, l, "mix", r["mix"])
            p = order(a["rel"], b["rel"])
            check(f"{d} flat wave l={l}", p > 3.5 and b["rel"] < 2e-5 and b["mix"] < 1e-9,
                  f"relative error {a['rel']:.1e} {b['rel']:.1e}, order {p:.2f}, other degrees {b['mix']:.1e}")
        for field, l in (("f", 2), ("f", 4), ("psi", 2), ("psi", 4), ("f", 8), ("psi", 8)):
            a, b = res["wave_" + field, n, 100, 5, l], res["wave_" + field, n, 200, 5, l]
            # the radii 1, 2 and 4, where the wave is not buried under the center's r^l
            va, vb = a["at"][2:], b["at"][2:]
            size = max(map(abs, vb))
            diff = max(abs(x - y) for x, y in zip(va, vb)) / size
            note("long_wave_" + field, n, 200, 5, l, "resolution_difference", diff)
            check(f"{d} {field} wave l={l} to u = 6", a["u"] == 6 and b["u"] == 6 and diff < 0.03,
                  f"nr 100 and 200 differ by {diff:.1e}")
    r = res["round", 2.0, 0, 3, 0]
    asph = float(r["aspherical"][0])
    note("round_data", 2.0, "", 3, 2, "largest_l_ge_2", asph)
    check("D 4 round data stay round", r["verdict"] == ["dispersed"] and asph < 1e-12,
          f"{r['verdict'][0]}, largest coefficient of l >= 2: {asph:.1e}")

    head = ["test", "n", "nr", "nl", "l", "quantity", "value"]
    if not mutate and "--check" in sys.argv:
        with open(TABLE, encoding="utf-8", newline="") as fh:
            stored = list(csv.reader(fh))[1:]
        same = len(stored) == len(rows)
        for a, b in zip(stored, rows):
            x, y = float(a[-1]), float(b[-1])
            same = same and a[:-1] == [str(v) for v in b[:-1]] and (max(x, y) < 1e-12 or abs(x - y) <= 0.05 * max(x, y))
        check("stored table", same, "matches to 5 % (values below 1e-12 are rounding)")
    elif not mutate:
        os.makedirs(os.path.dirname(TABLE), exist_ok=True)
        with open(TABLE, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(head)
            w.writerows(rows)
    print("FAIL: " + "; ".join(failed) if failed else "all tests passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
