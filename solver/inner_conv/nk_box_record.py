#!/usr/bin/env python3
"""nk_box_record.py: the record data/nk_box<n>.json of a finished run of nk_box.py, and its rows in data/nk_box_nodes.csv (#361, proof/A_all.md section 7).

    python3 nk_box_record.py n DIR N join.log --center=LOG --inverse0=LOG --code=DIR [--Jc=.. --Mc=.. --M2=.. --dN=.. --d1=..] [--check [--mutate=z]]

DIR holds poly.json and the samples s<N>_<i>.npz; join.log and the two control logs are what "nk_box.py join" printed (the controls with --mutate=center and
inverse0, on samples in which only the two end nodes are made with the wrong polynomial). --code is the folder the run's programs were in. n is the number of the
range. The options are those the samples were made with. A row of nk_box_nodes.csv is the sample of one node: e is the largest e it serves, D = 2 + 1/e, near the
largest column near the block and of omega, high the high powers, wide the high harmonics. The rows of range n are replaced.
--check writes nothing and exits 1 unless the stored record and rows are what the run gives; with --mutate=z, which alters the
run's Z before the comparison, it must exit 1.

Recorded (range 4; BOX is the folder of poly.json and the samples, LOGS holds the three join logs, CODE the programs' copy with its COMMIT file):

    python3 nk_box_record.py 4 BOX 55 LOGS/box4-join.log --center=LOGS/box4-join-center.log --inverse0=LOGS/box4-join-inverse0.log --code=CODE \
        --Jc=130 --Mc=71 --M2=131 --dN=170 --d1=28

BOX was made by "nk_point.py START D 66 31 --Jc=130 --Mc=71 --rho=41/1024 --goal=1e-27 --its=100 --centre=1 --save=BOX/ck.json" at the 12 D of
"nk_box.py nodes 21/6250 1/198 12". START is the center at D = 250, walked from the raw-data file I361-modes/center/inf130.json (D = inf) to D = 300 and
then to 250 with the same options. Then "nk_box.py inverse 21/6250 1/198 12 BOX 76 31 k --Jc=130 --Mc=71 --M2=33 --d1=28 --rho=41/1024" for each k, and
"poly" and "sample ... 55 i" of nk_box.py with the options above and --rho=41/1024."""
import csv
import hashlib
import io
import json
import os
import re
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
NODES = os.path.join(DATA, "nk_box_nodes.csv")


def read(path):
    with open(path, encoding="utf-8", errors="replace") as f:
        return f.read()


def parse(text):
    """the numbers of a join log"""
    num = r"([-+.\de]+)"
    z = re.search(rf"^Z {num}; \|X'F''\| <= {num}; r {num}:", text, re.M)
    near = re.search(rf"^near columns: at the nodes {num}, on the box {num} .*high powers {num}; high harmonics {num}; tau {num}", text, re.M)
    xf = re.search(rf"^X'F: at the nodes {num}, on the box {num} ", text, re.M)
    delta = re.search(r"^Delta at D = (\S+): \[(.*?)\]; at D = (\S+): \[(.*?)\]", text, re.M)
    end = re.search(r"^(CLOSES|DOES NOT CLOSE): every real D from (\S+) to (\S+), .*?\(degree (\d+)\), (\d+) nodes, J (\d+), M (\d+), rho (\S+)", text, re.M)
    return z, near, xf, delta, end


def main():
    opt = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--") and "=" in v)
    n, folder, N, log = [v for v in sys.argv[1:] if not v.startswith("--")]
    z, near, xf, delta, end = parse(read(log))
    poly = json.loads(read(os.path.join(folder, "poly.json")))
    samples = [np.load(os.path.join(folder, f"s{N}_{i}.npz")) for i in range(int(N))]
    box = [str(v) for v in samples[0]["box"]]
    a, b = Fraction(box[0]), Fraction(box[1])
    controls = {}
    for name in ("center", "inverse0"):
        text = read(opt[name])
        verdict = parse(text)[4]
        assert "DOES NOT CLOSE" in text and (verdict is None or verdict.group(1) != "CLOSES"), f"the control log of {name} does not say that it does not close"
        m = re.search(r"^Z ([-+.\de]+);", text, re.M)
        controls[name] = f"Z {float(m.group(1)):.0f}" if m else "does not close: a sample is not finite"
    sha = {f: hashlib.sha256(open(os.path.join(opt["code"], f), "rb").read()).hexdigest()[:16] for f in ("nk_box.py", "nk_point.py", "nk_fixed.py")}
    record = {"box": [str(a), str(b)], "D": [end.group(2), end.group(3)], "rho": end.group(8), "J": int(end.group(6)), "M": int(end.group(7)),
              **{k: int(opt[k]) for k in ("Jc", "Mc", "M2", "dN", "d1") if k in opt}, "nodes": int(end.group(5)), "degree": int(end.group(4)),
              "Z": z.group(1), "C": z.group(2), "R": xf.group(2), "radius": z.group(3), "closes": end.group(1) == "CLOSES",
              "at_nodes": near.group(1), "near": near.group(2), "high": near.group(3), "wide": near.group(4), "tau": near.group(5),
              "controls": controls, "w": poly["w"], "Delta": {delta.group(1): delta.group(2), delta.group(3): delta.group(4)},
              "code": {"commit": read(os.path.join(opt["code"], "COMMIT")).strip()[:9], "sha256": sha}}
    rows = []
    for v in samples:
        e = float(v["e"])
        rows.append([n, f"{2 + 1 / e:.6g}", f"{e:.10g}", f"{float(v['own']):.6f}", f"{float(v['high']):.6f}", f"{float(v['wide']):.6f}"])
    with open(NODES, newline="") as f:
        old = list(csv.reader(f))
    kept = [r for r in old[1:] if r[0] != n]
    new = [old[0]] + sorted(kept + rows, key=lambda r: int(r[0]))
    out = io.StringIO()
    csv.writer(out, lineterminator="\n").writerows(new)
    path = os.path.join(DATA, f"nk_box{n}.json")
    text = json.dumps(record, indent=1) + "\n"
    if opt.get("mutate") == "z":
        assert "--check" in sys.argv, "--mutate=z is for --check"
        text = text.replace(f'"Z": "{record["Z"]}"', f'"Z": "{record["Z"]}9"')
    if "--check" in sys.argv:
        same = os.path.exists(path) and read(path) == text and [r for r in old[1:] if r[0] == n] == rows
        print(f"range {n}: the stored record and rows {'are' if same else 'ARE NOT'} what {folder} gives")
        return 0 if same else 1
    with open(path, "w", newline="\n") as f:
        f.write(text)
    with open(NODES, "w", newline="") as f:
        f.write(out.getvalue())
    print(f"{path}: {'closes' if record['closes'] else 'does not close'}, Z {record['Z']}, r {record['radius']}; {len(rows)} rows of {NODES}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
