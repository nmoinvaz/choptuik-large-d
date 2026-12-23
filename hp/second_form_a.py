#!/usr/bin/env python3
"""A form S state of the second echoing solution (#1326) in form A, double-double, for scan_hp.py.

    python3 second_form_a.py convert S_STATE.npz OUTDIR [--threads 6] [--tol 1e-22] [--it_max 12] [--w 24]
        [--kfreeze 13] [--plan_tol 1e-32] [--mutate none|flipK] [--pass 1e-9] [--corrector dn|newton]

convert: the form S state (hp/form_s.py, eight parts, held p1 harmonics above --kfreeze at 0) as form A's vector in
double-double (form_s.form_a_dd: each node's a and the horizon's a_h from B's slaving at 40 digits), saved as
OUTDIR/formA_D<D>_start.npz with the meta scan_hp.py reads (D, M, nodes, kt, kc, ks); Newton in form A at the state's
own D with --kfreeze, saved as OUTDIR/formA_D<D>.npz; one record in OUTDIR/convert.jsonl with Delta of both forms,
their difference, |F|, A and the series tails. Exit 0 when form A converged and |Delta_A - Delta_S| <= --pass (1e-9),
1 otherwise.

A = sqrt(D - 2) |first harmonic of p1| (second_solution_csv.py's definition), from the exact sum of the parts.

probe STATE OUTDIR [--ks_list 100,504] [--dD 1e-3] [--gain_max 1e3]: the foothold of a form A state (hp format) for a walk in
D: |F| at its own D and at D - dD, the same vector. Exit 0 iff |F(D - dD)| / dD <= --gain_max; --mutate scale replaces the
gain by 1 and must pass a state that fails (the control).

--mutate flipK (K odd, 3 to 13): before Newton, p1's harmonic K is given the opposite sign, which is a different
state. Newton must then not return to the same Delta: the script exits 1 on its own pass test (the control, #1326).
"""
import argparse
import json
import os
import sys
import time
from types import SimpleNamespace

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
from hpkernel.driver import load, make_solver, save  # noqa: E402

from form_s import form_a_dd  # noqa: E402
from octo_corrector import load_o  # noqa: E402
from pinning import band_coeffs, band_field, dd_add  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402
from scan_hp import freeze_p1, solve_at, tails  # noqa: E402


def amplitude(zh, zl, D, M):
    """A = sqrt(D - 2) |c1|, c1 the first harmonic of p1 (the first M unknowns, odd field on the half grid)"""
    with mp.workprec(256):
        z = [mp.mpf(float(h)) + mp.mpf(float(l)) for h, l in zip(zh[:M], zl[:M])]
        c = mp.fsum(z[j] * mp.expjpi(-mp.mpf(j) / M) for j in range(M)) * 2 / M
        return float(abs(c) * mp.sqrt(mp.mpf(float(D)) - 2))


def delta_exact(parts):
    with mp.workprec(256):
        return mp.fsum(mp.mpf(float(p[-1])) for p in parts)


def flip_harmonic(zh, zl, M, k):
    """p1's harmonic k with its sign reversed (the field minus twice its band)"""
    co = band_coeffs(zh[:M], zl[:M], M, [k])
    bh, bl = band_field([(-2 * co[0][0], -2 * co[0][1])], [k], M)
    zh, zl = zh.copy(), zl.copy()
    zh[:M], zl[:M] = dd_add(zh[:M], zl[:M], bh, bl)
    return zh, zl


def cmd_convert(a):
    require_raw(os.path.join(a.outdir, "convert.jsonl"), allow=a.allow_unraw)
    os.makedirs(a.outdir, exist_ok=True)
    z8, meta = load_o(a.state)
    M, nodes = int(meta["M"]), [float(x) for x in meta["nodes"]]
    D = float(meta["D_str"])
    with mp.workdps(60):
        dS = delta_exact(z8)
    zh, zl = (np.ascontiguousarray(v) for v in form_a_dd(z8, meta))
    kf = a.kfreeze
    zh, zl = freeze_p1(zh, zl, SimpleNamespace(kfreeze=kf), M)
    kt, kc, ks = int(meta.get("kt", 36)), int(meta["kc"]), int(meta["ks"])
    tag = f"formA_D{D:.4f}"
    save(os.path.join(a.outdir, tag + "_start.npz"), zh, zl, dict(D=D, M=M, nodes=nodes, kt=kt, kc=kc, ks=ks))
    if a.mutate.startswith("flip"):
        zh, zl = flip_harmonic(zh, zl, M, int(a.mutate[4:]))
    ns = SimpleNamespace(kt=kt, kc=kc, ks=ks, threads=a.threads, kfreeze=kf, horizon_alpha=a.horizon_alpha,
                         tol_step=a.plan_tol, hmax=0.05, jac="dd", corrector=a.corrector, tol=a.tol, w=a.w,
                         verbose=True, junk_only=False, delta_tol=1e-14, polish_from=1e-12, polish_its=4, lm=a.lm,
                         lm_newton_after=1e-22)
    print(f"D {D}: form S state as form A, converging ({a.corrector}, w {a.w}, tol {a.tol:g})", flush=True)
    s, zh2, zl2, hist, ok, dt = solve_at(D, zh, zl, ns, nodes, M, a.it_max)
    with mp.workdps(60):
        dA = delta_exact((zh2, zl2))
        diff = dA - dS
    tc, th = tails(s, zh2, zl2, nodes, M)
    piv = hist[-1].get("piv") if hist else None
    passed = ok and abs(float(diff)) <= a.pass_
    rec = dict(D=D, M=M, nodes=nodes, kt=kt, kc=kc, ks=ks, kfreeze=kf, tol=a.tol, source=a.state, mutate=a.mutate,
               piv=piv, F_start=hist[0]["F"] if hist else None, F=hist[-1]["F"] if hist else None, its=len(hist), converged=ok, seconds=round(dt, 1),
               Delta_A=float(dA), Delta_A_str=mp.nstr(dA, 25), Delta_S_str=mp.nstr(dS, 25), diff=float(diff),
               A=amplitude(zh2, zl2, D, M), A_S=amplitude(z8[0], z8[1], D, M), tail_c=tc, tail_h=th, passed=passed)
    with open(os.path.join(a.outdir, "convert.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    save(os.path.join(a.outdir, tag + ("" if a.mutate == "none" else "_" + a.mutate) + ("" if ok else "_notconv") + ".npz"),
         zh2, zl2, dict(D=D, M=M, nodes=nodes, kt=kt, kc=kc, ks=ks))
    print(f"D {D}: form A {'converged' if ok else 'NOT converged'} in {len(hist)} steps, |F| "
          f"{rec['F'] if rec['F'] is None else format(rec['F'], '.2e')}, Delta_A - Delta_S = {float(diff):+.3e} "
          f"(limit {a.pass_:g}), A {rec['A']:.12f} ({'PASS' if passed else 'FAIL'}), {dt:.0f} s", flush=True)
    return 0 if passed else 1


def cmd_probe(a):
    """foothold: |F| of a form A state in hp format at D and at D - dD, same vector. The ratio |F(D - dD)| / dD is the
    gain of the horizon series to a step in D: about 1 for the known solution, and the step a predictor can take is
    about 1e-3 / ratio. Exit 0 iff the ratio is at most --gain_max."""
    z_h, z_l, m = load(a.state)
    M, nodes, D = int(m["M"]), [float(x) for x in m["nodes"]], float(m["D"])
    kt, kc = int(m.get("kt", 36)), int(m["kc"])
    rows = []
    for ks in a.ks_list:
        for dD in (0.0, a.dD):
            s = make_solver(D - dD, M, nodes=nodes, kt=kt, kc=kc, ks=ks, threads=a.threads, kfreeze=a.kfreeze,
                            horizon_alpha=0)
            s.set_segs(s.plan(z_h, z_l, a.plan_tol, 0.05))
            Fh, _ = s.residual(z_h, z_l)
            rows.append(dict(ks=ks, dD=dD, F=float(np.abs(np.asarray(Fh)).max())))
    worst = max(r["F"] for r in rows if r["dD"]) / a.dD
    if a.mutate == "scale":
        worst = 1.0
    rec = dict(D=D, state=a.state, M=M, nodes=nodes, kc=kc, kfreeze=a.kfreeze, dD=a.dD, rows=rows, gain=worst,
               gain_max=a.gain_max, passed=worst <= a.gain_max, mutate=a.mutate)
    os.makedirs(a.outdir, exist_ok=True)
    with open(os.path.join(a.outdir, "probe.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    for r in rows:
        print(f"D {D} dD {r['dD']:g} ks {r['ks']}: |F| {r['F']:.2e}")
    print(f"D {D}: gain |F(D-dD)|/dD = {worst:.2e} (max {a.gain_max:g}) {'FOOTHOLD' if rec['passed'] else 'NO FOOTHOLD'}")
    return 0 if rec["passed"] else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["convert", "probe"])
    ap.add_argument("state")
    ap.add_argument("outdir")
    ap.add_argument("--ks_list", type=lambda t: [int(x) for x in t.split(",")], default=[100, 504])
    ap.add_argument("--dD", type=float, default=1e-3)
    ap.add_argument("--gain_max", type=float, default=1e3)
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--tol", type=float, default=1e-22)
    ap.add_argument("--it_max", type=int, default=12)
    ap.add_argument("--w", type=int, default=24)
    ap.add_argument("--kfreeze", type=int, default=13)
    ap.add_argument("--plan_tol", type=float, default=1e-32)
    ap.add_argument("--corrector", default="dn", choices=["dn", "dnp", "newton"])
    ap.add_argument("--horizon_alpha", type=int, default=0)
    ap.add_argument("--lm", type=int, default=0)
    ap.add_argument("--mutate", default="none")
    ap.add_argument("--pass", dest="pass_", type=float, default=1e-9)
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    if a.cmd == "probe":
        if a.mutate not in ("none", "scale"):
            raise SystemExit("probe: --mutate none or scale")
        sys.exit(cmd_probe(a))
    if a.mutate != "none" and not (a.mutate.startswith("flip") and a.mutate[4:].isdigit()):
        raise SystemExit("--mutate none or flipK")
    sys.exit(cmd_convert(a))


if __name__ == "__main__":
    main()
