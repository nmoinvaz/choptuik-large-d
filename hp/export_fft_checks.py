#!/usr/bin/env python3
"""The checks of D's FFT form (HP_FFT_DMAT=1) against the dense products in hp's f64 Jacobian as
data/fft_dmat_checks.csv: one row per form of each run of hp/fft_dmat_check.py that data/raw_sources.csv registers for
this reader (role fft_log, one log file each), read from the raw-data repository's git objects at REV (default
origin/main; the clone needs a fetch, never a checkout).

Columns: source, the log; machine, its folder's machine; check, speed, rate or jac (from the lines the log holds);
state, D, M and tilt, from the log's first state line (tilt empty where the log does not say); form, dense, FFT or
control (mutate 2, an f64 Jacobian known to be wrong); quantity and value: the median call's seconds (speed; empty when
the run ended before its median line), rho, the spectral radius of I - J J64^-1 (rate), or max e, the largest column
error of J64 against the double-double J (jac); jacobian_s, the Jacobian's seconds (speed: the median; rate: the one
call); detail, the calls of every pair (speed: call/Jacobian seconds, pair by pair) or e in the classes j%4 = 0..3 and
its median (jac); change_from_dense, value / dense's value - 1; status, pass (only OK lines), fail (a BAD line) or
incomplete (no verdict line: the run timed out or was stopped).

    cd hp && python3 export_fft_checks.py [--raw CLONE] [--rev REV]            writes data/fft_dmat_checks.csv
    cd hp && python3 export_fft_checks.py --verify [--raw CLONE] [--rev REV]   rebuilds it, compares cell by cell
    cd hp && python3 export_fft_checks.py --verify --mutate=swap|status        the controls: each must fail --verify
      swap    the dense and FFT lines read as each other's
      status  a BAD line read as OK
The raw commit read for the committed table is in the registry's notes (raw_sources.csv).
"""
import argparse
import csv
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from raw_sources import GIT_LOCATION_VARS, pairs  # noqa: E402

OUT = os.path.join(HERE, "data", "fft_dmat_checks.csv")
RAW = os.path.join(HERE, "..", "..", "choptuik-large-d-raw")
COLS = ["source", "machine", "check", "state", "D", "M", "tilt", "form", "quantity", "value", "jacobian_s", "detail",
        "change_from_dense", "status"]
NUM = r"[-+0-9.eE]+"
HEAD = re.compile(rf"^(\S+\.npz): D ({NUM}) M (\d+)(?:.* tilt (True|False))?")
PAIR = re.compile(rf"pair (\d+): dense ({NUM}) s \(Jacobian ({NUM}) s\), FFT ({NUM}) s \(Jacobian ({NUM}) s\)")
MEDIAN = re.compile(rf"^median call: dense ({NUM}) s, FFT ({NUM}) s .*Jacobian: dense ({NUM}) s, FFT ({NUM}) s")
RATE = re.compile(rf"^\s+(dense|FFT|control): newton_mixed ({NUM}) s \(Jacobian ({NUM}) s, LU ({NUM}) s\); rho ({NUM});")
JAC = re.compile(rf"^(dense|FFT|control)\s+({NUM})\s+(\d+)\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})$")
VERDICT = re.compile(r"^(OK|BAD)\s")


def show(raw, rev, path):
    """the file's text at rev"""
    env = {k: v for k, v in os.environ.items() if k not in GIT_LOCATION_VARS}
    out = subprocess.run(["git", "-C", raw, "show", f"{rev}:{path}"], capture_output=True, text=True, env=env)
    if out.returncode:
        sys.exit(f"export_fft_checks: git show {rev}:{path} failed: {out.stderr.strip()}")
    return out.stdout


def parse(path, text, mutate="none"):
    """the rows of one log"""
    lines = text.splitlines()
    head = next((HEAD.match(ln) for ln in lines if HEAD.match(ln)), None)
    if head is None:
        sys.exit(f"export_fft_checks: {path} has no state line")
    verdicts = [m[1] for m in (VERDICT.match(ln) for ln in lines) if m]
    if mutate == "status":
        verdicts = ["OK" for _ in verdicts]
    status = "incomplete" if not verdicts else "fail" if "BAD" in verdicts else "pass"
    swap = {"dense": "FFT", "FFT": "dense"} if mutate == "swap" else {}
    base = dict(source=path, machine=path.split("/")[0].split("-", 1)[1], state=head[1], D=head[2], M=head[3],
                tilt=head[4] or "", status=status)
    rows = {}
    pr = [m for m in (PAIR.search(ln) for ln in lines) if m]
    med = next((MEDIAN.match(ln) for ln in lines if MEDIAN.match(ln)), None)
    if pr:
        for k, form in ((2, "dense"), (4, "FFT")):
            f = swap.get(form, form)
            rows[f] = dict(base, check="speed", form=f, quantity="median call s",
                           value=med[1 if form == "dense" else 2] if med else "",
                           jacobian_s=med[3 if form == "dense" else 4] if med else "",
                           detail=" ".join(f"{m[k]}/{m[k + 1]}" for m in pr))
    for m in (RATE.match(ln) for ln in lines):
        if m:
            f = swap.get(m[1], m[1])
            rows[f] = dict(base, check="rate", form=f, quantity="rho", value=m[5], jacobian_s=m[3], detail="")
    for m in (JAC.match(ln) for ln in lines):
        if m:
            f = swap.get(m[1], m[1])
            rows[f] = dict(base, check="jac", form=f, quantity="max e", value=m[2], jacobian_s="",
                           detail=f"classes {m[4]} {m[5]} {m[6]} {m[7]}; median {m[8]}")
    if not rows:
        sys.exit(f"export_fft_checks: {path} has no result lines")
    if len({r["check"] for r in rows.values()}) != 1:
        sys.exit(f"export_fft_checks: {path} mixes checks")
    d = rows.get("dense", {}).get("value")
    for r in rows.values():
        v = r["value"]
        r["change_from_dense"] = repr(float(v) / float(d) - 1) if v and d and r["form"] != "dense" else ""
    return [rows[f] for f in ("dense", "FFT", "control") if f in rows]


def build(raw, rev, mutate="none"):
    out = []
    for path, role in pairs("export_fft_checks"):
        out += parse(path, show(raw, rev, path), mutate)
    return out


def write(rows, path=OUT):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=RAW)
    ap.add_argument("--rev", default="origin/main")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--mutate", default="none", choices=["none", "swap", "status"])
    a = ap.parse_args()
    rows = build(a.raw, a.rev, a.mutate)
    if not a.verify:
        if a.mutate != "none":
            sys.exit("export_fft_checks: a control is for --verify, not for writing the table")
        write(rows)
        print(f"wrote {OUT}: {len(rows)} rows")
        return 0
    old = list(csv.DictReader(open(OUT, newline="")))
    cells = [(i, c) for i in range(max(len(old), len(rows))) for c in COLS]
    bad = [(i, c) for i, c in cells if i >= len(old) or i >= len(rows) or old[i].get(c) != rows[i].get(c)]
    print(f"{len(cells) - len(bad)}/{len(cells)} cells agree" + (f"; first difference row {bad[0][0]} {bad[0][1]}" if bad else ""))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
