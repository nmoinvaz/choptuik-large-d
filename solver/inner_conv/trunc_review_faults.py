#!/usr/bin/env python3
"""trunc_review_faults.py: faulty copies of trunc_bound.py and of the --cut code of nk_point.py, for the review of proof/A_all_truncation.md (#361, point 11).

Each fault is a one-line textual change of a copy (the files of this folder are copied to a scratch folder, nothing in the repository changes). The copy runs and its printed numbers are compared with the
unchanged program's:
  trunc_bound.py  (2 s)   needs the certificate's log and trunc_norms.json:  M0, the Z, R, C, r and r_big rows
  nk_point.py     (20 s)  at the small configuration of trunc_cut_check.py (block 24, 3; center 44, 9; --cut=9) with two box sizes: --M2=21 (the columns reach 2M + 3, so `wide` is 0) and --M2=15
                          (`wide` is computed); the lines compared are the one with R, Op, |X'A| and the one with the five column classes and Z, and the verdict;  and trunc_cut_check.py (3 s, exit code)
For trunc_bound.py the search stops at M = 420 (a fault that never closes would otherwise search to 2001).\nVerdict per fault: SAME = the copy prints the same numbers (the fault is invisible to the program's output); DIFF = the numbers change; CAUGHT = trunc_cut_check.py exits 1 on the copy.
    trunc_review_faults.py LOG NORMS.json START.npz WORKDIR [--only=name,name] [--procs=3]       START: conv.py zero first 46 0.0402 5,7,9 --out=START.npz
Writes WORKDIR/faults.tsv. Exit 0 always (it reports; it does not decide which faults must be seen)."""
import concurrent.futures as cf
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); PY = sys.executable
args = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
LOG, NORMS, START, WORK = [os.path.abspath(a) for a in args[:4]]

# (name, file, old, new, what it breaks)
TB = [
    ("tb_theta_noZ", "trunc_bound.py", "+ g * g * y / s.rho) * UP, g, a_c, a_W", ") * UP, g, a_c, a_W", "Lemma V without the term (1 - P)(c_M Z_M)"),
    ("tb_theta_ac", "trunc_bound.py", "a_c = s.rho * g * g * eps;", "a_c = s.rho * g * eps;", "a_c = rho gamma eps instead of rho gamma^2 eps"),
    ("tb_landing_exp", "trunc_bound.py", "math.exp(-sg * (2 * M + 2 - s.Mb - m))", "math.exp(-sg * (2 * M + 2 - m))", "block rows' double cost without M_b"),
    ("tb_landing_drop", "trunc_bound.py", "return (math.exp(-sg * (M + 1 - m)) + s.XA * double) * T * UP", "return (math.exp(-sg * (M + 1 - m))) * T * UP", "no block-row term in Lemma R and N"),
    ("tb_gain", "trunc_bound.py", "gg = 1 / (2 * a) + 1 / a ** 2", "gg = 1 / (2 * a)", "gain without the 1/a^2 part"),
    ("tb_shift", "trunc_bound.py", "a = (m1 - sh) * w;", "a = (m1 + sh) * w;", "Lemma D's a with m1 + s"),
    ("tb_N3", "trunc_bound.py", "+ D0 * nZ / a + tail)", "+ tail)", "Lemma D without N3"),
    ("tb_landing_tail", "trunc_bound.py", "+ s.XA * math.exp(-sg * (m1 - s.Mb)) * Om", "", "Lemma D's tail without the landing term"),
    ("tb_curv_k", "trunc_bound.py", "4 * s.XA * k * k * g2 * g2", "4 * s.XA * k * g2 * g2", "Lemma C with k instead of k^2"),
    ("tb_curv_cauchy", "trunc_bound.py", "/ (r2 - rb) ** 2)", "/ (r2 - rb))", "Lemma C: Cauchy radius to the first power"),
    ("tb_curv_g", "trunc_bound.py", "4 * s.XA * k * k * g2 * g2", "4 * s.XA * k * k * g2", "Lemma C with g2 instead of g2^2"),
    ("tb_r", "trunc_bound.py", "r = 2 * R / (1 - Z) if Z < 1", "r = R / (1 - Z) if Z < 1", "the radius R/(1-Z) (half)"),
    ("tb_up", "trunc_bound.py", "return (float(m) + 10.0 ** -d) * 10 ** int(e or 0)", "return float(m) * 10 ** int(e or 0)", "the printed numbers not raised by one unit"),
    ("tb_margin", "trunc_bound.py", "if m0 + 2 - sh <= s.Mb + 8: continue", "if m0 + 2 - sh <= s.Mb: continue", "margin 8 above the block removed"),
    ("tb_ksigma", "trunc_bound.py", "damp = math.exp(-sg * (M + 1)) if M < math.inf else 0.0", "damp = 0.0", "n_c, n_Z without the cut's e^(-sigma (M + 1)) terms"),
    ("tb_D0", "trunc_bound.py", "n0[\"Y\"]; Dsg = (r / 2) * g * g * y;", "n0[\"Y\"]; Dsg = (r / 2) * g * y;", "D_sigma with gamma instead of gamma^2"),
]
CUT = [
    ("cut_pi_low", "nk_point.py", "g = f.cut(f.N, CUT + 1); return Fld(", "g = f.cut(f.N, CUT - 1); return Fld(", "the projection one harmonic too low"),
    ("cut_no_TE", "nk_point.py", "if m - 1 - l < len(TE): acc += TE[m - 1 - l] @ dc[l]", "if False: acc += TE[m - 1 - l] @ dc[l]", "delta c without the term delta c E"),
    ("cut_prop_scale", "nk_point.py", "dc[m] = acc * (s.rf / 2 / m)", "dc[m] = acc * (s.rf / m)", "delta c's integral without the 1/2"),
    ("cut_box_low", "nk_point.py", "if CUT: Lm = min(Lm, CUT + 1)", "if CUT: Lm = min(Lm, CUT - 1)", "the matrices' box two harmonics short"),
    ("cut_no_propagator", "nk_point.py", "k = np.exp(min(r * n[\"E\"] / 2, 300.0)); n = dict(n);", "k = 1.0; n = dict(n);", "Norms without the propagator"),
    ("cut_wide_guard", "nk_point.py", "wide = 0.0 if CUT and M2 >= 2 * CUT + 2 else", "wide = 0.0 if CUT and M2 >= CUT + 2 else", "wide = 0 from M2 = CUT + 2"),
    ("cut_leave", "nk_point.py", "leave = 0.0 if CUT and Lm >= CUT + 1 else 1.0", "leave = 0.0 if CUT else 1.0", "leave = 0 whatever the box"),
    ("cut_exp_steps", "nk_point.py", "while K + 2 <= x or tail(K) > 1e-38: K += 1", "while K + 2 <= x or tail(K) > 1e-3: K += 1", "the Picard series stopped at 1e-3"),
    ("cut_exp_nopi", "nk_point.py", "drop_powers(pi(c * E), N)", "drop_powers(c * E, N)", "c solves the uncut equation"),
    ("cut_W_nopi", "nk_point.py", "W = pi(c * Y).cut(N, L);", "W = (c * Y).cut(N, L);", "W not projected"),
    ("cut_G_nopi", "nk_point.py", "s.G = pi(c * Z).cut(N, L);", "s.G = (c * Z).cut(N, L);", "G not projected"),
    ("cut_curv_k", "nk_point.py", "return XA * k * k * g2 * g2 * (n[\"Y\"] + r2) / s.rf if k < np.inf", "return XA * k * g2 * g2 * (n[\"Y\"] + r2) / s.rf if k < np.inf", "C with k instead of k^2"),
    ("cut_E_nopi", "nk_point.py", "YY = scale(pi(Y * Y).cut(N, L), arb(1) / 2)", "YY = scale((Y * Y).cut(N, L), arb(1) / 2)", "E not projected (the box L = CUT + 1 cuts it anyway)"),
    ("cut_G_norm", "nk_point.py", "n[\"G\"] = max(n[\"G\"], k * n[\"c\"] * n[\"Z\"])", "pass", "G's propagator bound dropped"),
    ("cut_Mb", "nk_point.py", "J, M = int(a[2]), min(int(a[3]), CUT or 10 ** 9)", "J, M = int(a[2]), int(a[3])", "block harmonics not cut to M (no effect when M_b <= M)"),
    ("cut_dc_leibniz", "nk_point.py", "def rest(d): dc = s.propagate(d); return dc, S_Z + s.B(s.mul(\"Y\", s.o, s.v, dc))", "def rest(d): dc = s.I(d); return dc, S_Z + s.B(s.mul(\"Y\", s.o, s.v, dc))", "delta c = I(delta E) (no propagation)"),
]


def apply(work, fault):
    name, fn, old, new, _ = fault; p = os.path.join(work, fn); t = open(p).read()
    if t.count(old) != 1: raise SystemExit(f"fault {name}: the text to change occurs {t.count(old)} times in {fn}")
    open(p, "w").write(t.replace(old, new))


def clean(t): return [re.sub(r"^\[ *\d+ s\] ", "", l) for l in t.splitlines() if not l.startswith("[    0 s] code") and "code nk_point" not in l and not re.match(r"^\[ *\d+ s\] inverse", l)]


def run_bound(work):
    r = subprocess.run([PY, os.path.join(work, "trunc_bound.py"), LOG, NORMS, os.path.join(work, "out.csv"), "--Mmax=420"], capture_output=True, text=True, cwd=work, timeout=600)
    keys = ("M", "Z_near", "Z_high_wide", "Z_direct", "Z_omega", "Z_M", "R_M", "C_M", "r", "r_big", "closes"); rows = [eval(l) for l in r.stdout.splitlines() if l.startswith("{'M'")]
    first = [l for l in r.stdout.splitlines() if l.startswith("M0") or l.startswith("no odd")] + [" ".join(f"{k}={v}" for k, v in o.items() if k in keys) for o in rows[:1] + rows[-1:]]
    return r.returncode, first


def run_nk(work, m2):
    r = subprocess.run([PY, os.path.join(work, "nk_point.py"), START, "inf", "24", "3", "--Jc=44", "--Mc=9", "--cut=9", "--dN=10", "--d1=6", "--dm=6", f"--M2={m2}", "--rho=41/1024", "--goal=1e-14"], capture_output=True, text=True, cwd=work, timeout=1200)
    keep = [l for l in clean(r.stdout) if l.startswith("D inf") or l.startswith("columns") or l.startswith("|X'") or "CLOSES" in l]
    for i, l in enumerate(keep):
        keep[i] = re.sub(r"Delta = .*", "", l)
    return r.returncode, keep + (["ERR " + r.stderr.strip().splitlines()[-1]] if r.returncode not in (0, 1) and r.stderr.strip() else [])


def run_cutcheck(work):
    r = subprocess.run([PY, os.path.join(work, "trunc_cut_check.py"), START], capture_output=True, text=True, cwd=work, timeout=600); return r.returncode, [l for l in r.stdout.splitlines() if l.startswith("largest")]


def one(fault):
    name = fault[0]; work = os.path.join(WORK, "run_" + name)
    if os.path.exists(work): shutil.rmtree(work)
    shutil.copytree(HERE, work, ignore=shutil.ignore_patterns("__pycache__", "*.npz")); os.makedirs(os.path.join(work, "data"), exist_ok=True)
    if not fault[0].startswith("baseline"): apply(work, fault)
    if fault[1] == "trunc_bound.py": return name, dict(bound=run_bound(work))
    return name, dict(nk21=run_nk(work, 21), nk15=run_nk(work, 15), chk=run_cutcheck(work))


def main():
    os.makedirs(WORK, exist_ok=True); only = kw["only"].split(",") if "only" in kw else None
    faults = [("baseline", "trunc_bound.py", "", "", "unchanged"), ("baseline_nk", "nk_point.py", "", "", "unchanged")] + TB + CUT
    faults = [f for f in faults if only is None or f[0] in only or f[0].startswith("baseline")]
    res = {}
    with cf.ThreadPoolExecutor(int(kw.get("procs", 3))) as ex:
        for name, r in ex.map(one, faults): res[name] = r; print("done", name, flush=True)
    rows = []
    for f in faults:
        name, fn = f[0], f[1]; r = res[name]; base = res["baseline"] if fn == "trunc_bound.py" else res["baseline_nk"]
        if name.startswith("baseline"): rows.append((name, "-", "-", f[4])); continue
        if fn == "trunc_bound.py": v = "SAME" if r["bound"] == base["bound"] else "DIFF"; ex_ = f"exit {r['bound'][0]}"; det = "" if v == "SAME" else " | ".join(x[:140] for x in r["bound"][1][:2])
        else:
            same = r["nk21"] == base["nk21"] and r["nk15"] == base["nk15"]; v = "SAME" if same else "DIFF"; c = r["chk"]; ex_ = f"trunc_cut_check exit {c[0]}"; v += " CAUGHT" if c[0] != 0 else ""
            det = "" if same else ("M2=21: " + ("same" if r["nk21"] == base["nk21"] else "changed") + "; M2=15: " + ("same" if r["nk15"] == base["nk15"] else "changed"))
        rows.append((name, v, ex_, f[4] + (" -> " + det if det else "")))
    with open(os.path.join(WORK, "faults.tsv"), "w") as h:
        for row in rows: h.write("\t".join(row) + "\n")
    for row in rows: print("\t".join(row))
    import json
    json.dump({k: v for k, v in res.items()}, open(os.path.join(WORK, "faults.json"), "w"), indent=1, default=str); return 0


if __name__ == "__main__": sys.exit(main())
