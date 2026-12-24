#!/usr/bin/env python3
"""nk_box_second_faults.py: faulty copies of nk_box_second.py, run at a small size, against the program's own numbers.

    nk_box_second_faults.py run WORKDIR --centre=FILE [--procs=3] [--only=a,b] [--J=12 --M=11] [--Jw=N] [--probe=N] [--mem=GB] [--threads=N]
        writes WORKDIR/<name>.py for every fault (each text replacement must apply exactly once), runs the unbroken
        program and every copy on interval 3 at the small size, keeping logs in WORKDIR, and prints which of the program's
        printed lines each copy changes.  Exits 1 when a copy prints exactly the same lines as the program (not seen), or
        when a replacement does not apply.
    nk_box_second_faults.py list

The size is small so that it runs in about a minute and 2 GB: the certificate does not close there, so what is compared
is the printed numbers, not the verdict.  A copy that changes none of them is a fault the program's output cannot show."""
import argparse
import os
import re
import resource
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
PROGRAM = os.path.join(HERE, "nk_box_second.py")

# name: (what is broken, [(old, new), ...])
FAULTS = {
    "dp_sign": ("sign of the dP term in the derivative of E",
                [('        k = P.shape[0]; g[:k] += P\n', '        k = P.shape[0]; g[:k] -= P\n')]),
    "ch_sign": ("sign of the c h term in the derivative of Z",
                [('                z[cols] += F.row("c", p - q, atc)\n', '                z[cols] -= F.row("c", p - q, atc)\n')]),
    "er_sign": ("sign of the e u Z dZ coupling in dP",
                [('        P *= fac["er"]; lost["P"]', '        P *= -fac["er"]; lost["P"]')]),
    "drop_Edc": ("the path E dc left out of the derivative of c",
                 [('''            a = conv(n, nE, [(dE, Tc_E, Lc_E if track else None, [(m, p - 1 - m) for m in range(p)]),
                             (dc, TE_E, LE_E if track else None, [(m, p - 1 - m) for m in range(p)])], raw)''',
                   '''            a = conv(n, nE, [(dE, Tc_E, Lc_E if track else None, [(m, p - 1 - m) for m in range(p)])], raw)''')]),
    "drop_cdZ": ("the path c dZ left out of the derivative of Phi",
                 [('''                             (dZ, Tc_Z, Lc_Z if track else None, [(m, p - 1 - m) for m in range(p)])], raw)''',
                   '''                             ], raw)''')]),
    "toep_edge": ("the outermost harmonic of every field dropped from the convolutions",
                  [('            ok = np.abs(d) <= K; idx', '            ok = np.abs(d) < K; idx')]),
    "toep_two": ("the harmonic path of shift 2 dropped from the convolutions",
                 [('            ok = np.abs(d) <= K; idx', '            ok = (np.abs(d) <= K) & (np.abs(d) != 2); idx')]),
    "wlo_mid": ("the lower bound of omega taken as its value at the middle of the interval",
                [('        s.wlo = (wc[0] - sum(abs(x) for x in wc[1:])) * (1 - 1e-12)', '        s.wlo = wc[0]')]),
    "b_mid": ("the largest e of the interval taken as its middle in the constants",
              [('        b = float(s.b) * (1 + 1e-12) if er is None else er', '        b = float(s.m) if er is None else er')]),
    "disc_r2": ("the disc's radius in the interpolation error is twice the one of the constants",
                [('tau = max(s.Mh, s.Mw) * r ** -(PD + 1) / (1 - 1 / r)', 'tau = max(s.Mh, s.Mw) * (2 * r) ** -(PD + 1) / (1 - 1 / (2 * r))')]),
    "disc_exp": ("the interpolation error has one power of r too many",
                 [('tau = max(s.Mh, s.Mw) * r ** -(PD + 1) / (1 - 1 / r)', 'tau = max(s.Mh, s.Mw) * r ** -(PD + 2) / (1 - 1 / r)')]),
    "leb1": ("the Lebesgue constant set to 1", [('lam_leb = lebesgue(s.t)', 'lam_leb = 1.0')]),
    "far_rows_half": ("the bound for the powers above Jw halved",
                      [('far_rows = rr ** (Jw + 1 - q_of) * s.Cp', 'far_rows = 0.5 * rr ** (Jw + 1 - q_of) * s.Cp')]),
    "far_rows_exp": ("the decay of the powers above Jw one power too fast",
                     [('far_rows = rr ** (Jw + 1 - q_of) * s.Cp', 'far_rows = rr ** (Jw + 2 - q_of) * s.Cp')]),
    "far_j_half": ("the bound for the columns at powers J+2 and up halved",
                   [('s.zj = (1 / (2 * J + 3) + eps) * (dc * Z + cc * dZ) * UP', 's.zj = 0.5 * (1 / (2 * J + 3) + eps) * (dc * Z + cc * dZ) * UP')]),
    "omega_out": ("the omega column's bound set to zero",
                  [('        s.zcol = (total + rounding + interp + lam_leb * delta + tail) * UP\n',
                    '        s.zcol = (total + rounding + interp + lam_leb * delta + tail) * UP; s.zcol[0] = 0.0\n')]),
    "omega_bound0": ("the bound of the omega column in the disc and in the tails set to zero",
                     [('    return colbound(F, rho, c, 0.0, sZ, sO)\n', '    return {k: 0.0 * v for k, v in colbound(F, rho, c, 0.0, sZ, sO).items()}\n')]),
    "dbz_out": ("the omega derivative of B left out of the columns",
                [('            if omega: z[0] += fac["dbz"][p - 1] * F.row("Z", p - 1, mZ)\n', '')]),
    "adag_rows": ("the operator norm of A taken as the largest row sum, not column sum",
                  [('        s.v = sum(np.abs(Ai).sum(axis=0) for Ai in s.A) * UP', '        s.v = sum(np.abs(Ai).sum(axis=1) for Ai in s.A) * UP')]),
    "lost_out": ("the harmonics beyond L not counted", [('lam = lost_solve(lost, s.F1a, float(RHO), cons)\n        g = gam(4 * (Jw + 3) * (2 * len(s.mZ)', 'lam = 0 * lost_solve(lost, s.F1a, float(RHO), cons)\n        g = gam(4 * (Jw + 3) * (2 * len(s.mZ)')]),
    "D_off": ("1/(1 + e1 (2p+2)) taken as 1/(1 + e1 (2p+1)) in the columns",
              [('        D = 1 / (1 + e1 * (2 * np.arange(J + 2) + 2))', '        D = 1 / (1 + e1 * (2 * np.arange(J + 2) + 1))')]),
    "round_out": ("the rounding of the matrix products left out",
                  [('        rounding = gam(2 * n + 20) * (s.v @ absD) + gam(2 * PD + 20) * (s.v[:n - 1] @ absPhi) + 1e-14',
                    '        rounding = 0 * (gam(2 * n + 20) * (s.v @ absD) + gam(2 * PD + 20) * (s.v[:n - 1] @ absPhi))')]),
    "dlow_out": ("the error of the slaved fields in the columns left out",
                 [('        s.dlow, s.dall = diff(h, F1l, F0l), diff(h, F1a, F0a)', '        s.dlow, s.dall = 0.0, 0.0')]),
    "z2_half": ("Z2 halved", [('        s.Z2 = s.adag * best[0] * (1 + 1e-6)', '        s.Z2 = 0.5 * s.adag * best[0] * (1 + 1e-6)')]),
    "y0_all_out": ("the slaved fields' error on all powers left out of Y0",
                   [('tail=tail / (1 - q), all=al0 * eta(s.eps_all, None))', 'tail=tail / (1 - q), all=0.0)')]),
}

KEYS = [("disc", r"disc: "), ("field errors", r"field errors"), ("column bound", r"column bound"),
        ("inverse", r"approximate inverse"), ("largest", r"largest tail"), ("block", r"  block    largest"),
        ("rounding", r"  rounding largest"), ("interp", r"  interp   largest"), ("node", r"  node     largest"),
        ("tail", r"  tail     largest"), ("near Z", r"near columns: Z"), ("far harm", r"far harmonics"),
        ("far pow", r"far powers"), ("Y0", r"Y0 = "), ("Z2", r"Z2 = "), ("final", r"\S+ Z = "), ("probe", r"probe: ")]


def make(work):
    src = open(PROGRAM).read()
    bad = 0
    for name, (what, subs) in FAULTS.items():
        t = src
        for old, new in subs:
            if t.count(old) != 1:
                print(f"{name}: the text to replace occurs {t.count(old)} times"); bad += 1; break
            t = t.replace(old, new)
        else:
            open(os.path.join(work, name + ".py"), "w").write(t)
    return bad


def lines(path):
    """the program's numbers by key, without the clock"""
    out = {}
    for ln in open(path, errors="replace"):
        ln = re.sub(r"^\d\d:\d\d:\d\d ", "", ln.rstrip("\n"))
        for key, pat in KEYS:
            if re.match(pat, ln) or (key == "final" and re.match(r"Z = ", ln)): out[key] = re.sub(r"^\d\d:\d\d:\d\d ", "", ln)
    return out


def run_one(work, name, cfg):
    script = os.path.join(work, name + ".py") if name != "base" else PROGRAM
    log = os.path.join(work, name + ".log")
    cmd = [sys.executable, "-u", script, "interval", "3", "--J", str(cfg.J), "--M", str(cfg.M), "--centre", cfg.centre,
           "--out", os.path.join(work, "out_" + name), "--redo"]
    if cfg.Jw: cmd += ["--Jw", str(cfg.Jw)]
    if cfg.probe: cmd += ["--probe", str(cfg.probe)]
    lim = lambda: (resource.setrlimit(resource.RLIMIT_AS, (cfg.mem << 30, cfg.mem << 30)), os.nice(10))
    env = dict(os.environ, OMP_NUM_THREADS=str(cfg.threads), OPENBLAS_NUM_THREADS=str(cfg.threads), VECLIB_MAXIMUM_THREADS=str(cfg.threads))
    t0 = time.time()
    with open(log, "w") as f:
        rc = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, preexec_fn=lim, env=env).returncode
    return name, rc, time.time() - t0


def cmd_run(cfg):
    os.makedirs(cfg.work, exist_ok=True)
    if make(cfg.work): return 1
    names = [n for n in FAULTS if not cfg.only or n in cfg.only.split(",")]
    with ThreadPoolExecutor(cfg.procs) as ex:
        res = list(ex.map(lambda n: run_one(cfg.work, n, cfg), ["base"] + names))
    base = lines(os.path.join(cfg.work, "base.log"))
    print("program at J = %d, M = %d:" % (cfg.J, cfg.M))
    for k, _ in KEYS: print("   ", base.get(k, "(missing)")[:150])
    same = []
    print(f"\n{'copy':14s} {'exit':>4s}  lines that differ from the program's   (what is broken)")
    for name, rc, sec in res[1:]:
        cur = lines(os.path.join(cfg.work, name + ".log"))
        diff = [k for k, _ in KEYS if cur.get(k) != base.get(k)]
        if not diff: same.append(name)
        print(f"{name:14s} {rc:4d}  {', '.join(diff) if diff else 'NONE'}   ({FAULTS[name][0]})")
    print("\nexit codes of the copies:", " ".join(f"{n}={rc}" for n, rc, _ in res[1:]))
    print("unchanged program: exit", res[0][1])
    print("copies that print the same numbers as the program:", ", ".join(same) if same else "none")
    return 1 if same else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=["run", "list"])
    ap.add_argument("work", nargs="?")
    ap.add_argument("--centre")
    ap.add_argument("--procs", type=int, default=3)
    ap.add_argument("--only")
    ap.add_argument("--Jw", type=int, default=0, help="the program's --Jw (default: its own)")
    ap.add_argument("--probe", type=int, default=0, help="the program's --probe: a copy that fails the probe exits 1")
    ap.add_argument("--mem", type=int, default=4, help="address space limit of each run, GB (J = 60 needs about 10)")
    ap.add_argument("--threads", type=int, default=1, help="BLAS threads of each run")
    ap.add_argument("--J", type=int, default=12)
    ap.add_argument("--M", type=int, default=11)
    cfg = ap.parse_args()
    if cfg.cmd == "list":
        for n, (w, _) in FAULTS.items(): print(f"{n:14s} {w}")
        return 0
    if not cfg.work or not cfg.centre: ap.error("run needs WORKDIR and --centre")
    return cmd_run(cfg)


if __name__ == "__main__":
    sys.exit(main())
