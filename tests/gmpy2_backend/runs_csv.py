"""runs_csv.py <scratch dir> <out.csv>: one row per run of run.sh (runs/) and run_script.sh (scripts/), with each run's
timing from /usr/bin/time -l, its exit status, the SHA-256 of its outputs and whether they equal its reference run's.

A check_numbers run (runs/<tag>) is compared with compare.py's rule (exit status, stdout, values log, stderr without the
timing lines) against the reference named in PAIRS; a script run (scripts/<name>_<0|1>) is compared on exit status and
stdout with its other arm (0: gmpy2 on, 1: MPMATH_NOGMPY=1).
"""
import ast
import csv
import hashlib
import os
import re
import subprocess
import sys

d, out = sys.argv[1:3]
HERE = os.path.dirname(os.path.abspath(__file__))
PAIRS = {"ref314_selftest": None, "g2on_selftest": "ref314_selftest", "g2off_selftest": "g2on_selftest",
         "planted_selftest": "g2on_selftest", "g2on_order": None, "g2off_order": "g2on_order", "ref314_order": "g2on_order"}
SCRIPTS = {"ecoc_planted": ("solver/proof", "entire_cert_omega_check.py planted"),
           "ecoc_real": ("solver/proof", "entire_cert_omega_check.py real"),
           "formula_exact": ("solver/data", "../formula_all.py --exact"),
           "dd_fits_10_45": (".", "hp/dd_fits_mp.py 10 45 --clean --dmax=60.1")}


def read(p):
    return open(p, encoding="utf-8", errors="replace").read() if os.path.exists(p) else ""


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()[:16] if os.path.exists(p) else ""


def timing(err):
    t = re.search(r"([\d.]+) real\s+([\d.]+) user\s+([\d.]+) sys", err)
    ins = re.search(r"(\d+)\s+instructions retired", err)
    rss = re.search(r"(\d+)\s+maximum resident set size", err)
    return (t.groups() if t else ("", "", "")) + (ins.group(1) if ins else "", rss.group(1) if rss else "")


def venv(py):
    return "venv-314" if "/venv-314/" in py else "venv-gmpy2" if "/venv-gmpy2/" in py else py


rows = []
for tag, ref in PAIRS.items():
    base = os.path.join(d, "runs", tag)
    if not os.path.exists(base + ".rc"):
        continue
    meta = dict(line.split(" ", 1) for line in read(base + ".meta").splitlines() if " " in line)
    real, user, sys_, ins, rss = timing(read(base + ".err"))
    start = re.search(r"start (\S+ \S+)\n.*load averages: ([\d.]+)", read(base + ".time"))
    same = ""
    if ref:
        same = "yes" if subprocess.run([sys.executable, os.path.join(HERE, "compare.py"), os.path.join(d, "runs"), ref, tag],
                                       capture_output=True).returncode == 0 else "no"
    if tag.startswith("planted"):                   # the control: a copy of g2off_selftest with one value moved by one ulp
        real = user = sys_ = ins = rss = ""
        start = None
    rows.append(dict(run=tag, venv=venv(meta.get("executable", "")), backend=meta.get("mpmath", "").split("backend ")[-1],
                     command="check_numbers.py " + " ".join(ast.literal_eval(meta.get("args", "[]"))), cwd=".",
                     exit=read(base + ".rc").strip(), wall_s=real, user_s=user, sys_s=sys_, instructions=ins, max_rss_bytes=rss,
                     start_utc=start.group(1) if start else "", load_1min_at_start=start.group(2) if start else "",
                     stdout_sha256=sha(base + ".out"), values_sha256=sha(base + ".values"), compared_with=ref or "",
                     identical=same))
for name, (cwd, cmd) in SCRIPTS.items():
    for arm in ("0", "1"):
        base = os.path.join(d, "scripts", f"{name}_{arm}")
        if not os.path.exists(base + ".rc"):
            continue
        other = os.path.join(d, "scripts", f"{name}_{'1' if arm == '0' else '0'}")
        real, user, sys_, ins, rss = timing(read(base + ".err"))
        start = re.search(r"start (\S+ \S+)\n.*load averages: ([\d.]+)", read(base + ".time"))
        same = "yes" if (read(base + ".out") == read(other + ".out") and read(base + ".rc") == read(other + ".rc")) else "no"
        rows.append(dict(run=f"{name}_{'on' if arm == '0' else 'off'}", venv="venv-gmpy2", backend=read(base + ".backend").strip(),
                         command=cmd, cwd=cwd, exit=read(base + ".rc").strip(), wall_s=real, user_s=user, sys_s=sys_,
                         instructions=ins, max_rss_bytes=rss, start_utc=start.group(1) if start else "",
                         load_1min_at_start=start.group(2) if start else "",
                         stdout_sha256=sha(base + ".out"), values_sha256="",
                         compared_with=f"{name}_{'off' if arm == '0' else 'on'}", identical=same))
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
SPEED = [("g2on_selftest", "g2off_selftest"), ("g2on_order", "g2off_order"), ("g2on_selftest", "ref314_selftest"),
         ("g2on_order", "ref314_order"), ("g2off_selftest", "ref314_selftest")] + \
        [(f"{n}_on", f"{n}_off") for n in ("formula_exact", "dd_fits_10_45")]   # the ecoc gmpy2 runs stop early
by = {r["run"]: r for r in rows}
for a, b in SPEED:
    if a in by and b in by:
        pct = [f"{k} {100 * (float(by[a][k]) / float(by[b][k]) - 1):+.1f}%" for k in ("wall_s", "user_s", "instructions")]
        print(f"time of {a} against {b}: {', '.join(pct)}")
for r in rows:
    print(f"{r['run']:22s} {r['venv']:11s} {r['backend']:7s} exit {r['exit']:>2s} wall {r['wall_s']:>8s} user {r['user_s']:>8s} "
          f"identical {r['identical'] or '-'}")
