#!/usr/bin/env python3
"""gamma = 1/lam of the growing mode at D 3.125 to 3.475, M 96, 128, 160, 256 and 320 (#1070), from hp/lowD_gamma.py's records,
as data/gamma_highM_lowD.csv: one row per accepted record.

Each record is read from the raw-data repository's git objects (`git show REV:path`, so the clone needs a fetch, never
a checkout). SOURCES lists every lowD_gamma.py record of #1070, with the state it ran on, where that state came from
and the raw file that names the state's git blob. A record is accepted when it ends with exactly one sign change of
det M(lam) in its bracket (n_signchanges 1) and F after the polish below 1e-27 (the issue's acceptance); the others are
listed as excluded and give no row. A lowD_gamma.py record in the three folders that SOURCES does not list fails the
export.

D is read as the solve read it. lowD_gamma.py takes D from the state's meta by json.loads, so it is the double nearest
the meta's decimal text, and hpkernel.driver.make_solver forms D - 2 from that double exactly (mp.mpf of a float). The
record stores the same double. So the D column is repr() of that double, and a reader takes float(D), not the decimal
(AGENTS.md, "Stored D"). The export checks that each state's meta D and M equal its record's.

state_origin: stored, a converged state an earlier task saved (T39-win, I927-mac, I1231-dh170), used as it is; lift,
a state made within #1070 from a state at another M. The one lift is dh170's D 3.15 M 96 state: the M 128 input
(I927-mac) resampled to M 96 by lowD_dd.py and re-converged in 4 Newton calls. dh170's README quotes the
coordinator's order for that lift (section "M 96 pair"); macm3b's README calls it a state made without the
coordinator's word, which was macm3b's own order. Its row is kept and marked.

Columns: D, M, lam and gamma (the record's, gamma = 1/lam in double, checked bit for bit), gamma_change_from_lower_M
(gamma minus gamma at the next lower M of the same D; the doubles' difference, exact by Sterbenz's lemma), n_sign
(n_signchanges), F_polish (max|F| after the polish), dets (determinants evaluated), wall_s (the script's own seconds),
state (the input's path in the raw repository), state_blob (its git blob at REV), state_origin, nodes (the state's
node count and its first and last node, from its meta), source (the record), raw_commit (the last raw commit that
changed the record at REV). The xtol of the root search, 1e-11 in lam, is a stopping tolerance, not an error bar.
gamma_change_from_lower_M is a resolution change, not a bound. At D 3.35 and 3.4 the two states also differ in their
nodes (13 from 0.005 at M 96, 15 from 0.0025 at M 160), so there the change mixes M with the node layout.

    cd hp && python3 export_gamma_highM_lowD.py [--raw CLONE] [--rev REV]            writes the table
    cd hp && python3 export_gamma_highM_lowD.py --verify [--raw CLONE] [--rev REV]   rebuilds it, compares cell by cell
    cd hp && python3 export_gamma_highM_lowD.py --verify --mutate=cell|drop|sign     the controls: each must fail --verify
      cell  one cell moved by one part in 1e9 (the first row's gamma)
      drop  one row dropped (the last)
      sign  a record with two sign changes admitted (the first accepted record read with n_signchanges 2, and the
            acceptance loosened to at least one)
--verify also checks every row of the table against the acceptance, each state's blob against the raw file that names
it, each state's meta D and M against its record, and gamma against 1/lam; it exits 1 on any difference. The committed
table was built from raw 36512b0b2.
"""
import argparse
import csv
import io
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from raw_sources import GIT_LOCATION_VARS  # noqa: E402

RAW = os.path.join(HERE, "..", "..", "choptuik-large-d-raw")
OUT = os.path.join(HERE, "data", "gamma_highM_lowD.csv")
COLS = ["D", "M", "lam", "gamma", "gamma_change_from_lower_M", "n_sign", "F_polish", "dets", "wall_s", "state",
        "state_blob", "state_origin", "nodes", "source", "raw_commit"]
F_BAR = 1e-27
FOLDERS = ("I1070-win2", "I1070-macm3", "I1070-dh170")
T39 = "T39-win/hp/data/lowD_states"
# (record, the state it ran on, state_origin, the raw file that names the state's blob), by D and M
SOURCES = [
    ("I1070-win2/full_m256/D3.125_M256.jsonl", "I1231-dh170/inputs/lowDhm_x0.000625-0.95_D3.1250_M256.npz", "stored",
     "I1070-win2/full_m256/README.md"),
    ("I1070-win2/full_m320/D3.125_M320.jsonl", "I1231-dh170/states/lift1231_D3.1250_M320.npz", "stored",
     "I1070-win2/full_m320/README.md"),
    ("I1070-dh170/lowD_gamma_D3.15_M96.jsonl", "I1070-dh170/states/lowD1070_D3.1500_M96.npz", "lift",
     "I1070-dh170/README.md"),
    ("I1070-macm3/lowD_gamma_D3.15_M128.jsonl", "I927-mac/inputs/lowDhm_x0.000625-0.9_D3.1500_M128.npz", "stored",
     "I1070-macm3/README.md"),
    ("I1070-macm3/lowD_gamma_D3.15_M128_r2.jsonl", "I927-mac/inputs/lowDhm_x0.000625-0.9_D3.1500_M128.npz", "stored",
     "I1070-macm3/README.md"),
    ("I1070-win2/r4_D3.15_M160.jsonl", "I927-mac/inputs/lowDhm_x0.000625-0.9_D3.1500_M160.npz", "stored",
     "I1070-win2/README.md"),
    ("I1070-win2/r3_D3.3_M160.jsonl", "I1231-dh170/inputs/lowDhm_x0.00125-0.9_D3.3000_M160.npz", "stored",
     "I1070-win2/README.md"),
    ("I1070-dh170/lowD_gamma_D3.35_M96.jsonl", f"{T39}/lowDvh96_D3.3500_M96.npz", "stored", "I1070-dh170/README.md"),
    ("I1070-win2/r2_D3.35_M160.jsonl", "I1231-dh170/inputs/lowDhm_D3.3500_M160.npz", "stored", "I1070-win2/README.md"),
    ("I1070-win2/r1a_D3.4_M96.jsonl", f"{T39}/lowDvh96_D3.4000_M96.npz", "stored", "I1070-win2/README.md"),
    ("I1070-win2/r1b_D3.4_M160.jsonl", "I1231-dh170/inputs/lowDmac_D3.4000_M160.npz", "stored", "I1070-win2/README.md"),
    ("I1070-macm3/lowD_gamma_D3.425_M96.jsonl", f"{T39}/lowDvh41_D3.4250_M96.npz", "stored", "I1070-macm3/README.md"),
    ("I1070-macm3/lowD_gamma_D3.425_M128_r2.jsonl", f"{T39}/lowDvh41_D3.4250_M128.npz", "stored",
     "I1070-macm3/README.md"),
    ("I1070-dh170/lowD_gamma_D3.45_M96.jsonl", f"{T39}/lowDvh41_D3.4500_M96.npz", "stored", "I1070-dh170/README.md"),
    ("I1070-dh170/lowD_gamma_D3.45_M128.jsonl", f"{T39}/lowDvh41_D3.4500_M128.npz", "stored", "I1070-dh170/README.md"),
    ("I1070-dh170/lowD_gamma_D3.475_M96.jsonl", f"{T39}/lowDvh41_D3.4750_M96.npz", "stored", "I1070-dh170/README.md"),
    ("I1070-dh170/lowD_gamma_D3.475_M128.jsonl", f"{T39}/lowDvh41_D3.4750_M128.npz", "stored",
     "I1070-dh170/README.md"),
]
ORIGINS = ("stored", "lift")


class Raw:
    """git objects of the raw clone at one revision"""

    def __init__(self, path, rev):
        self.path, self.rev, self.cache = path, rev, {}

    def git(self, *args, text=True):
        env = {k: v for k, v in os.environ.items() if k not in GIT_LOCATION_VARS}
        out = subprocess.run(["git", "-C", self.path, *args], capture_output=True, text=text, env=env)
        if out.returncode:
            err = out.stderr if text else out.stderr.decode(errors="replace")
            sys.exit(f"export_gamma_highM_lowD: git {' '.join(args)} failed: {err.strip()}")
        return out.stdout

    def show(self, path):
        if path not in self.cache:
            self.cache[path] = self.git("show", f"{self.rev}:{path}")
        return self.cache[path]

    def blob(self, path):
        return self.git("rev-parse", f"{self.rev}:{path}").strip()

    def meta(self, path):
        """the meta of an npz state, as lowD_gamma.py reads it (hpkernel.driver.load)"""
        import numpy as np
        return json.loads(str(np.load(io.BytesIO(self.git("show", f"{self.rev}:{path}", text=False)))["meta"]))

    def commit(self, path):
        return self.git("log", "-1", "--format=%h", "--abbrev=9", self.rev, "--", path).strip()

    def files(self, folder):
        return self.git("ls-tree", "-r", "--name-only", self.rev, "--", folder).split()


def record(raw, path):
    recs = [json.loads(ln) for ln in raw.show(path).splitlines() if ln.strip()]
    if len(recs) != 1:
        sys.exit(f"export_gamma_highM_lowD: {path} holds {len(recs)} records, not 1")
    return recs[0]


def accepted(rec, mutate):
    """the issue's acceptance: exactly one sign change in the bracket, F after the polish below 1e-27, a root"""
    n = rec.get("n_signchanges")
    sign_ok = (n is not None and n >= 1) if mutate == "sign" else n == 1
    if not sign_ok:
        return f"n_signchanges {n}, not 1"
    F = rec.get("F")
    if F is None or not F < F_BAR:
        return f"F after the polish {F}, not below {F_BAR:g}"
    if rec.get("lam") is None or rec.get("gamma") is None:
        return "no root (lam null)"
    return None


def build(raw, mutate="none"):
    """(rows, excluded, disagreements)"""
    rows, excluded, bad, planted = {}, [], [], False
    listed = {s[0] for s in SOURCES}
    for folder in FOLDERS:        # every lowD_gamma.py record in the folders must be a source
        for f in raw.files(folder):
            if f.endswith(".jsonl") and f not in listed and '"n_signchanges"' in raw.show(f):
                bad.append(f"{f} holds a lowD_gamma.py record that SOURCES does not list")
    cites = {}
    for path, state, origin, cite in SOURCES:
        if origin not in ORIGINS:
            sys.exit(f"export_gamma_highM_lowD: {path}: state_origin {origin!r} is not one of {ORIGINS}")
        rec = dict(record(raw, path))
        if mutate == "sign" and not planted and rec.get("n_signchanges") == 1:
            rec["n_signchanges"], planted = 2, True
        why = accepted(rec, mutate)
        if why:
            excluded.append((path, why))
            continue
        D, M = float(rec["D"]), int(rec["M"])
        if (D, M) in rows:
            sys.exit(f"export_gamma_highM_lowD: two accepted records at D {D} M {M}: {rows[(D, M)]['source']} and {path}")
        if rec["state"] != os.path.basename(state):
            bad.append(f"{path}: ran {rec['state']}, SOURCES names {state}")
        meta = raw.meta(state)
        if float(meta["D"]) != D or int(meta["M"]) != M:
            bad.append(f"{path}: D {D} M {M}, its state's meta D {meta['D']} M {meta['M']}")
        if meta.get("map") is not None or rec.get("map") is not None or rec.get("mutate_map") is not None:
            bad.append(f"{path}: a mapped or mutated run, not a reading on the uniform grid")
        if 1 / float(rec["lam"]) != float(rec["gamma"]):
            bad.append(f"{path}: gamma {rec['gamma']!r} is not 1/lam {1 / float(rec['lam'])!r}")
        blob = raw.blob(state)
        text = cites.setdefault(cite, " ".join(raw.show(cite).split()))
        if blob[:12] not in text or os.path.basename(state) not in text:
            bad.append(f"{path}: {cite} does not name the state {os.path.basename(state)} with blob {blob[:12]}")
        rows[(D, M)] = dict(D=repr(D), M=str(M), lam=repr(float(rec["lam"])), gamma=repr(float(rec["gamma"])),
                            gamma_change_from_lower_M="", n_sign=str(rec["n_signchanges"]), F_polish=repr(float(rec["F"])),
                            dets=str(rec["n_det"]), wall_s=repr(float(rec["seconds"])), state=state, state_blob=blob,
                            state_origin=origin, nodes=f"{len(meta['nodes'])} ({meta['nodes'][0]!r} to {meta['nodes'][-1]!r})",
                            source=path, raw_commit=raw.commit(path))
    for (D, M), r in rows.items():
        lower = [m for d, m in rows if d == D and m < M]
        if lower:   # two doubles within a factor 2 of each other: their difference is exact
            r["gamma_change_from_lower_M"] = repr(float(r["gamma"]) - float(rows[(D, max(lower))]["gamma"]))
    return [rows[k] for k in sorted(rows)], excluded, bad


def write(rows):
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def diff(have, rows):
    cells = [(i, c) for i in range(max(len(have), len(rows))) for c in COLS]
    bad = [(i, c) for i, c in cells if i >= len(have) or i >= len(rows) or have[i].get(c) != rows[i].get(c)]
    print(f"{os.path.basename(OUT)}: {len(cells) - len(bad)}/{len(cells)} cells agree"
          + (f"; first difference row {bad[0][0]} {bad[0][1]}" if bad else ""))
    return not bad


def table_accepts(have):
    """every row of the table meets the acceptance, read from the table itself"""
    bad = [r for r in have if r["n_sign"] != "1" or not float(r["F_polish"]) < F_BAR]
    for r in bad:
        print(f"table row D {r['D']} M {r['M']}: n_sign {r['n_sign']}, F_polish {r['F_polish']}: fails the acceptance")
    return not bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=RAW)
    ap.add_argument("--rev", default="origin/main")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--mutate", default="none", choices=["none", "cell", "drop", "sign"])
    a = ap.parse_args()
    raw = Raw(a.raw, a.rev)
    rows, excluded, bad = build(raw, a.mutate)
    for path, why in excluded:
        print(f"excluded: {path}: {why}")
    for b in bad:
        print("export_gamma_highM_lowD: disagreement:", b)
    if not a.verify:
        if a.mutate != "none":
            sys.exit("export_gamma_highM_lowD: a control is for --verify, not for writing the table")
        if bad:
            sys.exit("export_gamma_highM_lowD: the sources disagree (above); nothing written")
        write(rows)
        print(f"wrote {OUT}: {len(rows)} rows from raw {raw.git('rev-parse', '--short=9', a.rev).strip()}, "
              f"{len(excluded)} records excluded")
        return 0
    if a.mutate == "cell":
        rows[0]["gamma"] = repr(float(rows[0]["gamma"]) * (1 + 1e-9))
    elif a.mutate == "drop":
        rows = rows[:-1]
    with open(OUT, newline="") as f:
        rd = csv.DictReader(f)
        have, header = list(rd), rd.fieldnames
    ok = diff(have, rows)
    ok &= table_accepts(have)
    ok &= table_accepts(rows)
    if header != COLS:
        ok = False
        print(f"{os.path.basename(OUT)}: header {header}, not {COLS}")
    return 0 if ok and not bad else 1


if __name__ == "__main__":
    sys.exit(main())
