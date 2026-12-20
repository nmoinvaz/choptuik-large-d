#!/usr/bin/env python3
"""gamma = 1/lambda of the growing mode on the tilted table's states as data/gamma_tilted_lowD.csv: the readings of
hp/i1274/rii.py (residual inverse iteration on the mode matrix M(sigma), dense or in block storage) at one (D, M) each.

The files are the rows of data/raw_sources.csv whose reader is export_gamma_tilted, read from the raw-data repository's
git objects at REV (default origin/main; the clone needs a fetch, never a checkout). Role rii_row: a run whose result
row is the reading at its (D, M); role rii_check: a second run at a (D, M) that has a reading (another machine, dense
against block storage), whose lambda minus the reading's is check_dlam. A run of a control (mutate set) is refused, and
so are two readings at one (D, M) on one grid.

A run on a mapped grid (its state's meta has a map [s0, L], #1302's stretched grid) goes to data/gamma_stretched_lowD.csv
instead, with Mp (the mapped grid's M') and map_s0, map_L in place of M, and gamma_change_from_lower_Mp taken at the same D
and map. That table refuses two maps at one D, so that its readers may pair rows by D alone.

Columns: lam and gamma as rii.py prints them (25 digits); residual, the mode residual of the last step; steps; last_dlam,
the last step's change of lambda; ratio, |last_dlam / the one before|; tail_est = |last_dlam| ratio / (1 - ratio), the
geometric tail of the steps not taken (an estimate from the last two steps, not a bound); tol, the run's stop rule on
|dlam| / lambda; F_state, max|F| of the state the mode matrix was formed at; newton_steps, the Newton steps rii.py took
first; dlam_newton, the change of lambda those steps made (--compare); gamma_change_from_lower_M, gamma minus gamma at
the next lower M of the same D; residual_ok, 1 when residual is at most 1e-15.

    cd hp && python3 export_gamma_tilted.py [--raw CLONE] [--rev REV]            writes both tables
    cd hp && python3 export_gamma_tilted.py --verify [--raw CLONE] [--rev REV]   rebuilds them, compares cell by cell
    cd hp && python3 export_gamma_tilted.py --verify --mutate=pair|tail          the controls: each must fail --verify
      pair  the change is taken against the next higher M instead of the next lower
      tail  tail_est is |last_dlam| alone, without the ratio's geometric sum
The raw commit read for the committed table is in notes/LOWD_FIGURES.md.
"""
import argparse
import csv
import json
import os
import subprocess
import sys
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from raw_sources import GIT_LOCATION_VARS, pairs  # noqa: E402

OUT = os.path.join(HERE, "data", "gamma_tilted_lowD.csv")
OUT_S = os.path.join(HERE, "data", "gamma_stretched_lowD.csv")
RAW = os.path.join(HERE, "..", "..", "choptuik-large-d-raw")
RESIDUAL_BAR = 1e-15
COLS = ["D", "M", "lam", "gamma", "residual", "steps", "last_dlam", "ratio", "tail_est", "tol", "F_state",
        "newton_steps", "dlam_newton", "sigma", "plan", "match", "gamma_change_from_lower_M", "residual_ok", "check_dlam",
        "check_source", "state", "source"]
COLS_S = ["D", "Mp", "map_s0", "map_L"] + [c.replace("lower_M", "lower_Mp") for c in COLS[2:]]


def show(raw, rev, path):
    """the file's text at rev"""
    env = {k: v for k, v in os.environ.items() if k not in GIT_LOCATION_VARS}
    out = subprocess.run(["git", "-C", raw, "show", f"{rev}:{path}"], capture_output=True, text=True, env=env)
    if out.returncode:
        sys.exit(f"export_gamma_tilted: git show {rev}:{path} failed: {out.stderr.strip()}")
    return out.stdout


def run(raw, rev, path):
    """(result, steps, compare) of one rii.py output"""
    recs = [json.loads(ln) for ln in show(raw, rev, path).splitlines() if ln.strip()]
    res = [r for r in recs if r.get("kind") == "result"]
    if len(res) != 1:
        sys.exit(f"export_gamma_tilted: {path} has {len(res)} result rows, not 1")
    if res[0].get("mutate"):
        sys.exit(f"export_gamma_tilted: {path} is a control run (mutate {res[0]['mutate']!r}), not a reading")
    steps = sorted((r for r in recs if r.get("kind") == "step"), key=lambda r: r["step"])
    cmp_ = [r for r in recs if r.get("kind") == "compare"]
    return res[0], steps, cmp_[0] if cmp_ else None


def g(x):
    return "" if x is None else repr(float(x))


def build(raw, rev, mutate="none"):
    rows, checks = {}, []
    for path, role in pairs("export_gamma_tilted"):
        res, steps, cmp_ = run(raw, rev, path)
        grid = tuple(res["map"]) if res.get("map") else None
        key = (float(res["D"]), int(res["M"]), grid)
        if role == "rii_check":
            checks.append((key, path, res))
            continue
        if key in rows:
            sys.exit(f"export_gamma_tilted: two readings at D {key[0]} M {key[1]} map {grid}: {rows[key]['source']} and {path}")
        if grid and any(d == key[0] and m_ and m_ != grid for d, _, m_ in rows):
            sys.exit(f"export_gamma_tilted: two maps at D {key[0]} in the stretched table ({path})")
        d = [abs(float(s["dlam"])) for s in steps if s.get("dlam") is not None]
        last, prev = (d[-1], d[-2]) if len(d) >= 2 else (d[-1] if d else None, None)
        ratio = last / prev if last is not None and prev else None
        if mutate == "tail":
            tail = last
        else:
            tail = last * ratio / (1 - ratio) if ratio is not None and ratio < 1 else None
        fn = res.get("F_newton") or []
        rows[key] = dict(D=repr(key[0]), M=str(key[1]), lam=res["lam"], gamma=res["gamma"], residual=g(res["residual"]),
                         steps=str(res["steps"]), last_dlam=g(steps[-1]["dlam"]) if steps else "", ratio=g(ratio),
                         tail_est=g(tail), tol=g(res.get("tol")), F_state=g(res.get("F")),
                         newton_steps=str(max(len(fn) - 1, 0)), dlam_newton=g(cmp_["dlam"]) if cmp_ else "",
                         sigma=str(res.get("sigma", "")), plan=str(res.get("plan") or ""), match=str(res.get("match") or ""),
                         gamma_change_from_lower_M="", residual_ok="1" if float(res["residual"]) <= RESIDUAL_BAR else "0",
                         check_dlam="", check_source="", state=res.get("state", ""), source=path)
    for key, path, res in checks:
        if key not in rows:
            sys.exit(f"export_gamma_tilted: check {path} at D {key[0]} M {key[1]} has no reading to check")
        r = rows[key]
        r["check_dlam"] = g(Decimal(res["lam"]) - Decimal(r["lam"]))
        r["check_source"] = path
    for (D, M, grid), r in rows.items():
        Ms = sorted(m for d, m, gr in rows if d == D and gr == grid)
        i = Ms.index(M)
        j = i + 1 if mutate == "pair" else i - 1
        if 0 <= j < len(Ms):
            r["gamma_change_from_lower_M"] = g(Decimal(r["gamma"]) - Decimal(rows[(D, Ms[j], grid)]["gamma"]))
    order = sorted(rows, key=lambda k: (-k[0], k[1]))
    stretched = []
    for k in (k for k in order if k[2]):
        r = dict(rows[k])
        r["Mp"], r["map_s0"], r["map_L"] = r.pop("M"), repr(float(k[2][0])), repr(float(k[2][1]))
        r["gamma_change_from_lower_Mp"] = r.pop("gamma_change_from_lower_M")
        stretched.append(r)
    return [rows[k] for k in order if not k[2]], stretched


def write(rows, path=OUT, cols=COLS):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def compare(rows, path, cols):
    """(cells, differing cells) of the table at path against rows"""
    old = list(csv.DictReader(open(path, newline=""))) if os.path.exists(path) else []
    cells = [(i, c) for i in range(max(len(old), len(rows))) for c in cols]
    bad = [(i, c) for i, c in cells if i >= len(old) or i >= len(rows) or old[i].get(c) != rows[i].get(c)]
    print(f"{os.path.basename(path)}: {len(cells) - len(bad)}/{len(cells)} cells agree"
          + (f"; first difference row {bad[0][0]} {bad[0][1]}" if bad else ""))
    return len(bad)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=RAW)
    ap.add_argument("--rev", default="origin/main")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--mutate", default="none", choices=["none", "pair", "tail"])
    a = ap.parse_args()
    rows, stretched = build(a.raw, a.rev, a.mutate)
    if not a.verify:
        if a.mutate != "none":
            sys.exit("export_gamma_tilted: a control is for --verify, not for writing the table")
        write(rows)
        write(stretched, OUT_S, COLS_S)
        print(f"wrote {OUT}: {len(rows)} readings; {OUT_S}: {len(stretched)}")
        return 0
    bad = compare(rows, OUT, COLS) + compare(stretched, OUT_S, COLS_S)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
