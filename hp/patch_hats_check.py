#!/usr/bin/env python3
"""Checks a state written by patch_hats.py against the state it came from and the posted hats (#1161), by code that shares nothing
with patch_hats.py, pinning.py or octo_corrector.py: it reads the npz keys itself and gets p1's harmonics by solving the
M x M linear system p1_j = sum_k a_k cos(k theta_j) + b_k sin(k theta_j) (odd k < M, theta_j = pi j / M) in mpmath at 160 digits,
not by a discrete Fourier sum.

    python3 patch_hats_check.py OLD NEW HATS.csv --k=15,17 [--kind=far] [--bar=1e-100]
    python3 patch_hats_check.py OLD NEW --self --k=15,17        (NEW must carry OLD's own coefficients)

    python3 patch_hats_check.py emit OUT.csv --kind=far --from=15:STATE15,17:STATE17,19:STATE19
        (planted truth for the controls: a CSV in the refit's columns whose hats are the states' own coefficients of the named
        harmonic times sqrt(n); patch_vs_hat left empty so patch_hats.py skips its old-value check)

Exit 0 when every written harmonic equals the CSV's a_hat_sqrt_n / sqrt(n), b_hat_sqrt_n / sqrt(n) within the bar, every other odd
harmonic is unchanged within it, every array other than p1's M samples is bit-identical and the two states have the same keys and
meta except for the entries patch_hats.py adds. Otherwise exit 1, naming the harmonic or array."""
import csv
import json
import sys

import mpmath as mp
import numpy as np


PARTS = ["zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7"]


def odd_harmonics(M):
    return list(range(1, M, 2))


def basis(M):
    """theta_j = pi j / M and the M x M matrix of cos(k theta_j), sin(k theta_j) over the odd k below M"""
    ks = odd_harmonics(M)
    th = [mp.pi * j / M for j in range(M)]
    A = mp.matrix(M, M)
    for j in range(M):
        for i, k in enumerate(ks):
            A[j, i] = mp.cos(k * th[j])
            A[j, len(ks) + i] = mp.sin(k * th[j])
    return th, A


def harmonics(z, M, A):
    """{k: (a_k, b_k)} of the sum of a state's parts over its first M entries (p1's samples), by a linear solve"""
    ks = odd_harmonics(M)
    v = mp.matrix(M, 1)
    for j in range(M):
        v[j] = sum(mp.mpf(float(z[p][j])) for p in PARTS if p in z.files)
    x = mp.lu_solve(A, v)
    return {k: (x[i], x[len(ks) + i]) for i, k in enumerate(ks)}


def emit(argv):
    pos = [a for a in argv if not a.startswith("--")]
    fl = dict((a[2:].split("=", 1) + ["1"])[:2] for a in argv if a.startswith("--"))
    mp.mp.dps = 160
    rows = []
    for item in fl["from"].split(","):
        k, path = item.split(":", 1)
        k, z = int(k), np.load(path)
        meta = json.loads(str(z["meta"]))
        M = int(meta["M"])
        D = mp.mpf(meta["D_str"])
        _, A = basis(M)
        a, b = harmonics(z, M, A)[k]
        s = mp.sqrt(D - 2)
        rows.append(dict(kind=fl.get("kind", "far"), k=k, target_D=int(mp.nint(D)), pool_top_D="", sel_d="", sel_m="", eps="",
                         a_hat_sqrt_n=mp.nstr(a * s, 150), b_hat_sqrt_n=mp.nstr(b * s, 150), patch_vs_hat="", truth_err="",
                         patch_err=""))
    with open(pos[0], "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {pos[0]}: {len(rows)} rows")
    return 0


def main(argv):
    if argv and argv[0] == "emit":
        return emit(argv[1:])
    pos = [a for a in argv if not a.startswith("--")]
    fl = dict((a[2:].split("=", 1) + ["1"])[:2] for a in argv if a.startswith("--"))
    old_p, new_p = pos[0], pos[1]
    HK = [int(k) for k in fl["k"].split(",")]
    bar = mp.mpf(fl.get("bar", "1e-100"))
    mp.mp.dps = 160
    o, n = np.load(old_p), np.load(new_p)
    bad = []
    if sorted(o.files) != sorted(n.files):
        bad.append(f"keys differ: {sorted(o.files)} vs {sorted(n.files)}")
    mo, mn = json.loads(str(o["meta"])), json.loads(str(n["meta"]))
    added = {"hats", "patched_from"}
    diff = sorted(k for k in set(mo) | set(mn) if mo.get(k) != mn.get(k) and k not in added)
    if diff:
        bad.append(f"meta differs in {diff}")
    M = int(mo["M"])
    for p in PARTS:
        if p in o.files and not np.array_equal(o[p][M:], n[p][M:]):
            bad.append(f"array {p} outside p1's samples changed")
        if p in o.files and o[p].shape != n[p].shape:
            bad.append(f"array {p} changed shape")

    ks, parts = odd_harmonics(M), PARTS
    th, A = basis(M)

    def coeffs(z):
        return harmonics(z, M, A)
    co, cn = coeffs(o), coeffs(n)
    # the basis must reproduce the samples it was solved from
    # (a singular or mis-ordered system would pass the comparisons below with garbage)
    sn = [sum(mp.mpf(float(n[p][j])) for p in PARTS if p in n.files) for j in range(M)]
    rec = max(abs(sum(cn[k][0] * mp.cos(k * th[j]) + cn[k][1] * mp.sin(k * th[j]) for k in ks) - sn[j]) for j in range(M))
    if rec > mp.mpf("1e-120"):
        bad.append(f"the harmonic basis does not reproduce NEW's samples ({mp.nstr(rec, 3)})")

    if "self" in fl:
        want = {k: co[k] for k in HK}
    else:
        D = mp.mpf(mo["D_str"])
        rows = {}
        for r in csv.DictReader(open(pos[2])):
            if r["kind"] == fl.get("kind", "far") and int(r["k"]) in HK and int(float(r["target_D"])) == int(mp.nint(D)):
                rows.setdefault(int(r["k"]), []).append(r)
        for k in HK:
            if len(rows.get(k, [])) != 1:
                bad.append(f"the CSV has {len(rows.get(k, []))} rows for k {k}")
        if bad and any("CSV has" in b for b in bad):
            print("\n".join("FAIL: " + b for b in bad))
            return 1
        s = mp.sqrt(D - 2)
        want = {k: (mp.mpf(rows[k][0]["a_hat_sqrt_n"]) / s, mp.mpf(rows[k][0]["b_hat_sqrt_n"]) / s) for k in HK}
    print(f"{'k':>3} {'|NEW - want|':>14} {'|NEW - OLD|':>14}")
    for k in ks:
        dw = max(abs(cn[k][0] - want[k][0]), abs(cn[k][1] - want[k][1])) if k in want else None
        dn = max(abs(cn[k][0] - co[k][0]), abs(cn[k][1] - co[k][1]))
        print(f"{k:>3} {mp.nstr(dw, 3) if dw is not None else '-':>14} {mp.nstr(dn, 3):>14}" + ("  written" if k in want else ""))
        if dw is not None and dw > bar:
            bad.append(f"harmonic {k}: written value is {mp.nstr(dw, 3)} from the hat (bar {mp.nstr(bar, 3)})")
        if dw is None and dn > bar:
            bad.append(f"harmonic {k}: moved by {mp.nstr(dn, 3)} though not written (bar {mp.nstr(bar, 3)})")
    for b in bad:
        print("FAIL: " + b)
    print(f"{'FAIL' if bad else 'ok'}: {len(HK)} harmonics written, {len(ks) - len(HK)} others, meta {sorted(added & set(mn))}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
