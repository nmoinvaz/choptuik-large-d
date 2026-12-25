#!/usr/bin/env python3
"""trunc_cut_faults2.py: faulty copies of the --cut code of nk_point.py against trunc_cut_check2.py (#361, proof/A_all_truncation_review2.md).

Each fault is a one-line textual change of a copy of this folder (nothing in the repository changes). trunc_cut_check2.py runs on the copy at the small block (J 24, MB 3, M2 7, CUT 11)
and must exit 1 for every fault of MUST and 0 for the unchanged copy. The faults of SIZE are ones the check cannot see; their exit code is printed with the reason, and the harness does not
fail on them. The patterns are those of the file after the merge of 127a62bd8: two of the sixteen of trunc_review_faults.py (the wide guard and the delta c = I(delta E) line) match nothing there.

    trunc_cut_faults2.py START_M11.npz WORKDIR [--only=name,name] [--procs=3] [--mutate=nofault]     writes WORKDIR/faults2.tsv; exit 1 when the clean copy fails or a MUST fault passes
    --mutate=nofault: every copy stays unchanged, so the MUST faults pass the check: the harness must exit 1"""
import concurrent.futures as cf
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); PY = sys.executable
args = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
START, WORK = [os.path.abspath(a) for a in args[:2]]
NK = "nk_point.py"
# (name, old text, new text, what it breaks)
MUST = [
    ("pi_low", "g = f.cut(f.N, CUT + 1); return Fld(", "g = f.cut(f.N, CUT - 1); return Fld(", "the projection one harmonic too low"),
    ("no_TE", "if m - 1 - l < len(TE): acc += TE[m - 1 - l] @ dc[l]", "if False: acc += TE[m - 1 - l] @ dc[l]", "delta c without the term delta c E"),
    ("prop_scale", "dc[m] = acc * (s.rf / 2 / m)", "dc[m] = acc * (s.rf / m)", "delta c's integral without the 1/2"),
    ("box_low", "if CUT: Lm = min(Lm, CUT + 1)", "if CUT: Lm = min(Lm, CUT - 1)", "the matrices' box two harmonics short"),
    ("dc_leibniz", "if s.pro: dc = s.propagate(d); return dc, S_Z + s.B(s.mul(\"Y\", s.o, s.v, dc))", "if s.pro: dc = s.I(d); return dc, S_Z + s.B(s.mul(\"Y\", s.o, s.v, dc))", "delta c = I(delta E)"),
    ("exp_nopi", "drop_powers(pi(c * E), N)", "drop_powers(c * E, N)", "c solves the uncut equation"),
    ("E_nopi", "YY = scale(pi(Y * Y).cut(N, L), arb(1) / 2)", "YY = scale((Y * Y).cut(N, L), arb(1) / 2)", "E not projected (what Pi drops goes into E's remainder)"),
    ("W_nopi", "W = pi(c * Y).cut(N, L);", "W = (c * Y).cut(N, L);", "W not projected"),
    ("G_nopi", "s.G = pi(c * Z).cut(N, L);", "s.G = (c * Z).cut(N, L);", "G not projected"),
    ("exp_steps", "while K + 2 <= x or tail(K) > 1e-38: K += 1", "while K + 2 <= x or tail(K) > 1e-3: K += 1", "the Picard series stopped at 1e-3"),
    ("no_propagator", "k = np.exp(min(r * n[\"E\"] / 2, 300.0)); n = dict(n);", "k = 1.0; n = dict(n);", "Norms without the propagator"),
    ("G_norm", "n[\"G\"] = max(n[\"G\"], k * n[\"c\"] * n[\"Z\"])", "pass", "G's propagator bound dropped"),
    ("W_norm", "n[\"W\"] = max(n[\"W\"], k * n[\"c\"] * n[\"Y\"]);", "pass;", "W's propagator bound dropped"),
    ("wide_guard", "else CUT) else min(beyond(k)", "else CUT - 4) else min(beyond(k)", "wide = 0 although the columns of harmonic CUT - 2, CUT are not in the matrices"),
    ("high_c2", "(far.n[\"c\"] ** 2 / rf + far.d0 * far.back / (J + 3)) + errf", "(far.d0 * far.back / (J + 3)) + errf", "high without the c^2 / rho term"),
    ("col_tail", "+ aN * raised(N1 + 1 - j) for j, m in zip(jj, mc)])", "+ 0.0 for j, m in zip(jj, mc)])", "the columns without the tail beyond the box"),
    ("col_errV", "errV = XA * b0.op * g4(len(mt.jr)) * (2 * mt.m_it + 6) * np.ones(mt.nc)", "errV = 0.0 * np.ones(mt.nc)", "the columns without the rounding of the matrices (seen by merge_rounding_check.py, not by trunc_cut_check2.py)", "round"),
]
SIZE = [
    ("high_back", "far.d0 * far.back / (J + 3)) + errf", "0.0) + errf", "high without the d0 back term"),
    ("wide_Af", "+ Af * moved(k, sigf, sgf)", "", "wide without the moved-path term"),
    ("wide_land", "+ s.reach[2] * land(M2)", "", "wide without the landing term"),
    ("R_AG", "R = float((col[:n] * np.array([up(abs(z)) for z in s.inblock()])).sum()) * 1.001 + out + st.AG.e * Xn", "R = float((col[:n] * np.array([up(abs(z)) for z in s.inblock()])).sum()) * 1.001 + out", "R without the remainder of G (a bound the exact value never approaches)"),
    ("curv_k", "return XA * k * k * g2 * g2 * (n[\"Y\"] + r2) / s.rf if k < np.inf", "return XA * k * g2 * g2 * (n[\"Y\"] + r2) / s.rf if k < np.inf", "C with k instead of k^2 (only the curvature, which this check does not form)"),
    ("Mb", "J, M = int(a[2]), min(int(a[3]), CUT or 10 ** 9)", "J, M = int(a[2]), int(a[3])", "the block's harmonics not cut to M (no effect when MB <= M)"),
    ("leave", "leave = 0.0 if CUT and Lm >= CUT + 1 else 1.0", "leave = 0.0 if CUT else 1.0", "leave = 0 whatever the box (Lm >= CUT + 1 always holds with --cut)"),
    ("zw_G", "+ Amax * lost(gf) / w0", "", "the column of w without the part of G outside the box"),
    ("high_J", "far.d0 * far.back / (J + 3)) + errf", "far.d0 * far.back / (J + 30)) + errf", "high with 1/(J + 30) for 1/(J + 3)"),
]


def apply(work, fault):
    name, old, new = fault[:3]; p = os.path.join(work, NK); t = open(p).read()
    if t.count(old) != 1: raise SystemExit(f"fault {name}: the text to change occurs {t.count(old)} times in {NK}")
    if kw.get("mutate") != "nofault": open(p, "w").write(t.replace(old, new))


def one(fault):
    name = fault[0]; work = os.path.join(WORK, "run_" + name)
    if os.path.exists(work): shutil.rmtree(work)
    shutil.copytree(HERE, work, ignore=shutil.ignore_patterns("__pycache__", "*.npz"))
    if not name.startswith("clean"): apply(work, fault)
    by = fault[4] if len(fault) > 4 else "check2"
    cmd = [PY, os.path.join(work, "trunc_cut_check2.py"), START] if by == "check2" else [PY, os.path.join(work, "merge_rounding_check.py"), START, "inf", "24", "3", "--cut=11", "--Mc=11", "--M2=15", "--dL=10"]
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=work, timeout=3000)
    open(os.path.join(work, "out.txt"), "w").write(r.stdout + r.stderr)
    fails = [l[:200] for l in r.stdout.splitlines() if l.startswith("FAIL")] + ([r.stderr.strip().splitlines()[-1][:200]] if r.returncode not in (0, 1) and r.stderr.strip() else [])
    return name, r.returncode, fails


def main():
    os.makedirs(WORK, exist_ok=True); only = kw["only"].split(",") if "only" in kw else None
    faults = [("clean", "", "", "unchanged"), ("clean_round", "", "", "unchanged", "round")] + MUST + SIZE; faults = [f for f in faults if only is None or f[0] in only or f[0].startswith("clean")]; res = {}
    with cf.ThreadPoolExecutor(int(kw.get("procs", 3))) as ex:
        for name, code, fails in ex.map(one, faults): res[name] = (code, fails); print("done", name, code, flush=True)
    bad = []; rows = []
    for f in faults:
        code, fails = res[f[0]]; must = f in MUST
        verdict = ("CAUGHT" if code == 1 else "PASSED") if not f[0].startswith("clean") else ("OK" if code == 0 else "CLEAN FAILS")
        if f[0].startswith("clean") and code != 0 or must and code != 1: bad.append(f[0])
        rows.append("\t".join((f[0], "must" if must else ("size" if f in SIZE else "-"), f"exit {code}", verdict, f[3], " | ".join(x[5:120] for x in fails[:3]))))
    open(os.path.join(WORK, "faults2.tsv"), "w").write("\n".join(rows) + "\n"); print("\n".join(rows)); print("every MUST fault caught, the clean copy passes" if not bad else f"NOT AS REQUIRED: {bad}"); return 1 if bad else 0


if __name__ == "__main__": sys.exit(main())
