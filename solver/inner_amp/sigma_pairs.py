#!/usr/bin/env python3
"""#668: do independently made sigma_k sets agree within the quoted errors? A desk check on stored files, nothing recomputed.

    python3 sigma_pairs.py OUTDIR [--mutate=shift19|wrongk] [--allow_unraw]

Reference: the series E6 reads, scan45J1250 at each node (pade_geometry.REAL). Partners: every other stored sigF file at the same
node with sigma_13 or beyond (other J, K, precision: scan27..scan49, J750-J1500, p640-p1280). For each pair and each k = 13..22
that both hold, ratio_k = |sigma_k(ref) - sigma_k(partner)| / err_k, err_k the reference's quoted error (the one the E6 weights use,
sigma_err_fit.recompute at the file's own plateau steps with a1 from the K39 J1000 p960 file, or the file's stored sigma_err when
finite); the partner's own quoted error gives ratio_partner. A file's quoted error is a plateau step within its own run, so a
cross-run difference is an external test of it. What the pairs share: amp_flint_par.py, the S_1 family and its fit basis (phys,
--mf 6:12 in every file), the 20-digit strings the files store. What differs: J, K, precision (bits), the run and its machine.

Reading, written before any ratio was computed (t5's rule; the max is over k = 17..20 that the pair holds, at the node):
  TOO SMALL  a pair with max ratio >= 5: the quoted errors there are too small, the misfit is the data's.
  HOLD       every pair has max ratio <= 1: the errors hold, the members' form misses at high order.
  BETWEEN    otherwise (reported as such).
Control that must fire: --mutate=shift19 shifts the partner's sigma_19 by 10 x err_19 along the real axis; ratio_19 then lies in
[10 - r, 10 + r] with r its unshifted value (triangle inequality) and every other k is unchanged: the check passes. --mutate=wrongk
shifts sigma_18 instead; the same check at k = 19 must then fail.

Writes OUTDIR/sigma_pairs.csv (one row per node, partner, k) and sigma_pairs_table.csv (one row per node and partner: the ratios
for k = 13..22, the max over 17..20, files and their commits in choptuik-large-d).
"""
import csv
import glob
import json
import os
import subprocess
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
import pade_geometry as pg                                             # noqa: E402
import sigma_err_fit as se                                             # noqa: E402
import sigma_load as sl                                                # noqa: E402

KS = list(range(13, 23))
REF_DIR = "scan45J1250"
BIG, SMALL = 5.0, 1.0


def commit_of(path):
    try:
        return subprocess.check_output(["git", "log", "-1", "--format=%h", "--", os.path.abspath(path)], cwd=HERE, text=True,
                                       stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def a1_for(wf):
    return se.a1_of(json.load(open(os.path.join(HERE, "scan39J1000", f"sigF_w{wf:.4f}_K39_J1000_p960.json"))))


def quoted(r, wf):
    """absolute errors err_k of a file: its stored sigma_err when finite, else recomputed from its plateau steps"""
    stored = r.get("sigma_err") or []
    if stored and all(isinstance(x, (int, float)) and x < float("inf") for x in stored):
        return [float(x) for x in stored]
    return [float(e) for _, _, e, _ in se.recompute(r, a1_for(wf))]


def load(fn, wf):
    sig, r = sl.load_file(fn)
    return sig, quoted(r, wf), r


def main(argv):
    from raw_out import pop_allow, require_raw
    allow = pop_allow(argv)
    mut = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), None)
    out = [a for a in argv if not a.startswith("--")][0]
    require_raw(os.path.join(out, "x.csv"), allow=allow)
    os.makedirs(out, exist_ok=True)
    pg.NOISE_MODE = "measured"
    long_rows, table, ctl, verdict_pairs = [], [], [], []
    for wf in (0.99, 1.0, 1.01):
        ref_fn = sl.node_file(os.path.join(HERE, REF_DIR), wf)
        rsig, rerr, rrec = load(ref_fn, wf)
        eps = pg.noise_eps(wf)                        # the E6 weights' errors, relative
        dev = max(abs(rerr[k] / float(abs(rsig[k])) - eps[k]) / eps[k] for k in range(1, 23))
        if dev > 1e-12:
            raise SystemExit(f"wf {wf}: the reference's errors differ from pade_geometry.noise_eps by {dev}")
        for fn in sorted(glob.glob(os.path.join(HERE, "scan*", "sigF_*.json"))):
            if os.path.abspath(fn) == os.path.abspath(ref_fn):
                continue
            r0 = json.load(open(fn))
            if abs(float(r0["wf"]) - wf) > 1e-9 or len(r0["sigma_str"]) < 14:
                continue
            psig, perr, prec_ = load(fn, wf)
            psig = list(psig)
            if mut:
                kk = 19 if mut == "shift19" else 18
                if kk < len(psig):
                    with mp.workdps(sl.DPS_LOAD):             # the default 53 bits would round sigma_19 by 1e-4 of err
                        psig[kk] = psig[kk] + 10 * mp.mpf(rerr[19])
            ratios = {}
            for k in KS:
                if k < len(psig):
                    d = float(abs(rsig[k] - psig[k]))
                    ratios[k] = d / rerr[k]
                    long_rows.append(dict(wf=wf, partner=os.path.relpath(fn, HERE), k=k, delta=d, err_ref=rerr[k], ratio_ref=d / rerr[k],
                                          err_partner=perr[k], ratio_partner=d / perr[k] if perr[k] else float("inf")))
            if not ratios:
                continue
            m = [ratios[k] for k in (17, 18, 19, 20) if k in ratios]
            row = dict(wf=wf, partner=os.path.relpath(fn, HERE), J=r0["J"], K=r0["K"], prec=r0["prec"], max_17_20=max(m) if m else "",
                       partner_commit=commit_of(fn), ref_commit=commit_of(ref_fn))
            row.update({f"k{k}": ratios.get(k, "") for k in KS})
            table.append(row)
            if m:
                verdict_pairs.append((wf, row["partner"], max(m)))
            if mut and 19 in ratios:
                ctl.append((wf, row["partner"], ratios[19]))
    base = {}
    if mut:
        # unshifted ratios, for r in the triangle bound
        for wf in (0.99, 1.0, 1.01):
            ref_fn = sl.node_file(os.path.join(HERE, REF_DIR), wf)
            rsig, rerr, _ = load(ref_fn, wf)
            for fn in glob.glob(os.path.join(HERE, "scan*", "sigF_*.json")):
                r0 = json.load(open(fn))
                if os.path.abspath(fn) != os.path.abspath(ref_fn) and abs(float(r0["wf"]) - wf) < 1e-9 and len(r0["sigma_str"]) > 19:
                    psig, _, _ = load(fn, wf)
                    base[(wf, os.path.relpath(fn, HERE))] = float(abs(rsig[19] - psig[19])) / rerr[19]
        bad = [(w, p, v) for w, p, v in ctl if not (10 - base[(w, p)] - 1e-6 <= v <= 10 + base[(w, p)] + 1e-6)]
        print(f"control {mut}: {len(ctl)} pairs hold sigma_19; ratio_19 within 10 -+ unshifted ratio for {len(ctl) - len(bad)}; "
              f"fail {len(bad)}")
        print("  ratio_19 range", f"{min(v for _, _, v in ctl):.2f}..{max(v for _, _, v in ctl):.2f}")
        fired = bool(bad)
        for w, pth, v in bad[:12]:
            print(f"  outside: wf {w} {pth.split('/')[0]}: ratio_19 {v:.4f}, unshifted {base[(w, pth)]:.4f}")
        if mut == "shift19":
            print("check passes (as it must)" if not bad else "CHECK FAILS under shift19")
            return 0 if not bad else 1
        print(f"mutation {mut}: {'FIRED' if fired else 'DID NOT FIRE'}")
        return 0 if fired else 2
    tag = ""
    for name, rows in (("sigma_pairs" + tag + ".csv", long_rows), ("sigma_pairs_table" + tag + ".csv", table)):
        with open(os.path.join(out, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"{name}: {len(rows)} rows")
    for wf in (0.99, 1.0, 1.01):
        v = [x for x in verdict_pairs if x[0] == wf]
        print(f"wf {wf}: {len(v)} pairs reach k >= 17; largest max over k 17..20: {max(x[2] for x in v):.3g} ({max(v, key=lambda x: x[2])[1]})")
    allv = [x[2] for x in verdict_pairs]
    overall = "TOO SMALL" if max(allv) >= BIG else ("HOLD" if max(allv) <= SMALL else "BETWEEN")
    print(f"overall (all nodes, {len(allv)} pairs): {overall}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
