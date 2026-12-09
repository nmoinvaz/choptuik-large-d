"""
Tables and checks of #1232 Stage A (criteria.md A7) from the march_path.py / check_cr.py records.

  table   one row per converged point (last converged record per tag and D): D, Delta, floor, iterations, seconds, and F where the
          floor is 1e-7 or above (the pilot's bar), with the conditioning columns where the record has them
  C5      transit points at Im D = 2 and Re D >= 4: |Delta - Delta_K48| <= 3 |Delta_K56 - Delta_K48| + 1e-5, with the control
          Delta_K48 at conj(D), which must fail
  C2      conjugate: the descent from the mirrored state (tag LOW) against the conjugate of the descent from the state (tag UP), at
          every |Im D| both reached: |Delta_low - conj(Delta_up)| <= 3 max(floor_up, floor_low)
  C3      N change at each D present at two or more N: |Delta_N - Delta_N'|, the classification of criteria.md A7

usage: python3 stageA_report.py INPUTS RECORDS.jsonl [RECORDS.jsonl ...] [--table] [--c5] [--c2 UP,LOW] [--c3] [--selftest]
Exit status 1 when C5 fails or its control does not fire.
"""
import argparse, json, sys, os
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cut_jump import load_inputs                     # noqa: E402
from rho_extrap import formula_at                    # noqa: E402

mp.mp.dps = 30


def read(paths):
    """{(tag, N, D_re, D_im): record} of the last converged record of each point"""
    out = {}
    for p in paths:
        for ln in open(p):
            r = json.loads(ln)
            if "N2" in r:                                     # a refine_c.py record: the state's point at N2
                r = dict(r, tag="refine", N=r["N2"], Delta_re=r["Delta_N2_re"], Delta_im=r["Delta_N2_im"],
                         ok=r["status"] == "floor" and r["maxF"] < 1e-6)
            if r["ok"]:
                out[(r["tag"], r["N"], r["D_re"], r["D_im"])] = r
    return out


def table(recs):
    print(f"{'tag':>16} {'N':>3} {'D':>16} {'Re Delta':>16} {'Im Delta':>16} {'max|F|':>9} {'its':>3} {'s':>5} {'kept/max':>9} {'cut':>4}")
    for (tag, N, re, im), r in sorted(recs.items(), key=lambda kv: (kv[0][0], kv[1]["seconds"] * 0, -kv[0][2], -kv[0][3])):
        sv = f"{r['sv_kept_min'] / r['sv_max']:.1e}" if "sv_max" in r else ""
        print(f"{tag:>16} {N:>3} {re:>8g}{im:+.5g}i {r['Delta_re']:>16.12f} {r['Delta_im']:>16.12f} {r['maxF']:>9.2e} {r['iters']:>3} "
              f"{r['seconds']:>5.0f} {sv:>9} {r.get('n_below_cut', ''):>4}{'  F' if r['maxF'] >= 1e-7 else ''}")


def c5(cc, Js, recs, mut=None):
    bad, n = [], 0
    for (tag, N, re, im), r in sorted(recs.items()):
        if abs(im - 2) > 1e-9 or re < 4 or r.get("mutate"):
            continue
        d48 = complex(formula_at(cc, Js[48], (re, im if mut is None else -im)))
        d56 = complex(formula_at(cc, Js[56], (re, im if mut is None else -im)))
        d = complex(r["Delta_re"], r["Delta_im"])
        band = 3 * abs(d56 - d48) + 1e-5
        n += 1
        if abs(d - d48) > band:
            bad.append((tag, re, im, abs(d - d48), band))
    return n, bad


def c2(recs, up, low):
    """{(re, |im|): (record_up, record_low)} compared; returns (rows, bad)"""
    pick = lambda tag: {(re, round(abs(im), 9)): r for (t, N, re, im), r in recs.items() if t == tag}
    U, L = pick(up), pick(low)
    rows, bad = [], []
    for k in sorted(set(U) & set(L), reverse=True):
        du, dl = complex(U[k]["Delta_re"], U[k]["Delta_im"]), complex(L[k]["Delta_re"], L[k]["Delta_im"])
        diff, band = abs(dl - du.conjugate()), 3 * max(U[k]["maxF"], L[k]["maxF"])
        rows.append((k, diff, band))
        print(f"D = {k[0]:g} +-{k[1]:g}i  |Delta_low - conj(Delta_up)| = {diff:.2e}  band {band:.2e}  floors {U[k]['maxF']:.1e} {L[k]['maxF']:.1e}")
        if diff > band:
            bad.append(k)
    return rows, bad


def c3(recs):
    by = {}
    for (tag, N, re, im), r in recs.items():
        if r.get("mutate"):
            continue
        by.setdefault((re, im), {})[N] = complex(r["Delta_re"], r["Delta_im"])
    rows = []
    for D, v in sorted(by.items(), reverse=True):
        Ns = sorted(v)
        if len(Ns) < 2:
            continue
        ch = [abs(v[Ns[i + 1]] - v[Ns[i]]) for i in range(len(Ns) - 1)]
        cls = "resolved" if len(ch) >= 2 and ch[-1] < ch[-2] else ("one change only" if len(ch) == 1 else "N-limited")
        rows.append((D, Ns, ch, cls))
        print(f"D = {D[0]:g}{D[1]:+g}i  N {Ns}  changes {['%.2e' % c for c in ch]}  {cls}")
    return rows


def selftest(cc, Js):
    bad = []
    d48 = complex(formula_at(cc, Js[48], (5.0, 2.0)))
    d56 = complex(formula_at(cc, Js[56], (5.0, 2.0)))
    rec = lambda d: {("t", 32, 5.0, 2.0): dict(Delta_re=d.real, Delta_im=d.imag, ok=True)}
    if c5(cc, Js, rec(d48))[1]:
        bad.append("the formula itself fails C5")
    if not c5(cc, Js, rec(d48 + 1e-3))[1]:
        bad.append("a planted 1e-3 offset passes C5")
    if not c5(cc, Js, rec(d48), mut="conj")[1]:
        bad.append("the control does not fire")
    cr = lambda N, d: {("t", N, 2.5, 0.0): dict(Delta_re=1.0 + d, Delta_im=0.0, ok=True)}
    grow = {**cr(32, 0), **cr(48, 1e-3), **cr(64, 1e-2)}
    if c3(grow)[0][3] != "N-limited":
        bad.append("changes growing with N are not called N-limited")
    print("SELFTEST", "FAIL: " + "; ".join(bad) if bad else "PASS")
    sys.exit(1 if bad else 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs")
    ap.add_argument("records", nargs="*")
    ap.add_argument("--table", action="store_true")
    ap.add_argument("--c5", action="store_true")
    ap.add_argument("--c3", action="store_true")
    ap.add_argument("--c2", default=None, help="UPTAG,LOWTAG")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    cc, Js = load_inputs(a.inputs)
    if a.selftest:
        selftest(cc, Js)
    recs = read(a.records)
    if a.table:
        table(recs)
    rc = 0
    if a.c5:
        n, bad = c5(cc, Js, recs)
        _, bad_c = c5(cc, Js, recs, mut="conj")
        print(f"C5: {n} points at Im D = 2, Re D >= 4; {len(bad)} outside the band; control (conj D) outside the band at {len(bad_c)}")
        for b in bad:
            print("   FAIL", b)
        rc = 1 if bad or (n and not bad_c) else 0
    if a.c2:
        rows, bad = c2(recs, *a.c2.split(","))
        print(f"C2: {len(rows)} levels compared, {len(bad)} outside the band" + ("" if rows else "  (nothing to compare)"))
        rc = rc or (1 if bad or not rows else 0)
    if a.c3:
        c3(recs)
    sys.exit(rc)


if __name__ == "__main__":
    main()
