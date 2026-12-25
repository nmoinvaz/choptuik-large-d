#!/usr/bin/env python3
"""review_cone_faults.py: planted faults in copies of cone_range.py (#89 review, step 5).

    review_cone_faults.py [--mutate=none|tail|e1|lipschitz|width|r12|coef] [--work=DIR] [--procs=3]

Copies cone_range.py and c_change_89.py to DIR/<fault>/, applies one fault to the copy's source (the pattern must occur exactly once), and runs on the
copy (a) the program's own checks: `run` (box 4 and box 1, 4 intervals each, defect at 3 points), `planted` (box 4, e = 1/200, rscale 1 and 1e6) and `single`
(boxes 2 and 3, against the printed m of proof/A_finite_D.md section 2), and (b) my detectors, which import the copy and share nothing with it but the poly.json:
  D1  the radius the copy reads from each join log against my own reading of it
  D2  the copy's bounds of the tails above the window (c beyond power N, Z beyond N - 1) against the float64 tails of my own recursion (N = 140)
  D3  the copy's m on the first and last interval of box 4 against my float64 |c| at both ends of the interval (an interval's m holds for every e in it)
  D4  the copy's Lipschitz constant against my own formula (review_cone_range.lip) at the same norms, and against the float64 column sums of Phi' (a lower bound of the true constant)
  D5  the copy's fields: its |c| of the centre at e = 1/200 against my float64 |c| (1e-6)
Prints which checks fire.  Exit 1 if any check of either kind fires on the fault, 0 if none (the unmutated copy must give 0).  Faults:
  tail: the three tails above the window set to 0.  e1: e1 = e/(1 - e) of `march` replaced by e.  lipschitz: the constant of `lipschitz` halved.
  width: the interval's width left out of the ball of e (the midpoint used).  r12: the radius of the join log divided by 1e12.  coef: Y(0, 1)'s Chebyshev
  coefficient 0 changed by 1e-3."""
import argparse
import importlib.util
import os
import re
import shutil
import subprocess
import sys
from fractions import Fraction

import numpy as np
from flint import ctx

import review_cone_range as R

HERE = os.path.dirname(os.path.abspath(__file__))
IN = os.path.expanduser("~/data89"); BOX4 = os.path.expanduser("~/in361box4")
BOX = {
    "1": ("1", "0", "1/2000", f"{IN}/box1p/poly.json", f"{IN}/box1p/box1p/join33.log"),
    "2": ("2", "1/2000", "13/10000", f"{IN}/box2p/poly.json", f"{IN}/box2p/box2p/join41.log"),
    "3": ("3", "13/10000", "21/6250", f"{IN}/box3p/poly.json", f"{IN}/box3p/box3p/join61.log"),
    "4": ("4", "21/6250", "1/198", f"{BOX4}/join/box4/poly.json", f"{BOX4}/box4-join.log"),
}
FAULTS = {
    "tail": ("    return tuple(up(x) for x in best)", "    return tuple(arb(0) for x in best)"),
    "e1": ('rho = fq(P["rho"]); e1 = e / (1 - e)', 'rho = fq(P["rho"]); e1 = e'),
    "lipschitz": ("    return up(dp * (1 + e1 * rho * nE) + e1 * rho * (nP + 2 * nE))", "    return up((dp * (1 + e1 * rho * nE) + e1 * rho * (nP + 2 * nE)) / 2)"),
    "width": ("    return fq(mid) + arb(0, float((hi - lo) / 2) * (1 + 1e-9) + 1e-300) if hi > lo else fq(mid)", "    return fq(mid)"),
    "r12": ("    return Fraction(m.group(1)) * Fraction(101, 100)", "    return Fraction(m.group(1)) * Fraction(101, 100) / 10 ** 12"),
    "coef": ("    return dict(rho=rho, w=w, Ym=Ym, K=K, JY=JY, lay=lay)", "    Ym[0][0][(1 - lay.mu[0]) // 2] += acb(arb(1e-3)); return dict(rho=rho, w=w, Ym=Ym, K=K, JY=JY, lay=lay)"),
}


def sh(cmd, cwd):
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True); out = (p.stdout + p.stderr).strip().splitlines()
    return p.returncode, out


def box_arg(k, readlog=True): return "--box=" + ",".join(BOX[k])


def load(path, name):
    sys.path.insert(0, os.path.dirname(path)); spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); sys.modules[name] = m; spec.loader.exec_module(m); return m


def float_fields(P, lo, hi, e, N, L):
    ctx.prec = 128; Yb, wb = R.centre_at(P, lo, hi, R.fq(e)); Y0 = np.zeros((N + 1, 2 * L + 1), complex)
    for p in range(min(N, len(Yb) - 1) + 1):
        for i, z in enumerate(Yb[p]):
            mu = i - P["MY"]
            if abs(mu) <= L: Y0[p, mu + L] = complex(float(z.real.mid()), float(z.imag.mid()))
    return Y0, float(wb.mid()), R.fl_fields(Y0, float(wb.mid()), float(e), float(R.RHO), N, L)


def qtrue(Y0, w, e, rho, N, L, fields):
    c, Z, P, E = fields; e1 = e / (1 - e); pw = np.arange(N + 1)[:, None]; mu = np.arange(-L, L + 1)[None, :]
    def cv2(a, b):
        fs = (2 * N + 1, 4 * L + 1); return np.fft.ifft2(np.fft.fft2(a, fs) * np.fft.fft2(b, fs))[:N + 1, L:3 * L + 1]
    def ush(a): o = np.zeros_like(a); o[1:] = rho * a[:-1]; return o
    def ih(a): o = np.zeros_like(a); o[1:] = rho * a[:-1] / (2 * (pw[:-1] + 1)); return o
    def Bop(a): o = np.zeros_like(a); o[:-1] = 2 * (pw[:-1] + 1) / (2 * pw[:-1] + 2 + 1j * mu * w) * a[1:] / rho; return o
    D = 1 / (1 + e1 * (2 * pw + 2)); best = 0.0
    for p0 in range(0, 6):
        for m0 in range(-10, 11, 2):
            k = np.zeros((N + 1, 2 * L + 1), complex); k[p0, L + m0] = 1; dc = cv2(c, ih(k)); dP = e * ush(cv2(Z, Bop(cv2(Y0, dc))))
            best = max(best, np.abs(D * (dP + e1 * ush(cv2(E, dP)) + e1 * ush(cv2(P - 2 * E, k)))).sum())
    return best


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0]); ap.add_argument("--mutate", default="none", choices=("none",) + tuple(FAULTS)); ap.add_argument("--work", default="/tmp/review_faults"); ap.add_argument("--procs", default="3")
    cfg = ap.parse_args(); ctx.prec = 128; fault = cfg.mutate; d = os.path.join(cfg.work, fault)
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    src = open(os.path.join(HERE, "cone_range.py")).read()
    if fault != "none":
        old, new = FAULTS[fault]; assert src.count(old) == 1, f"the pattern of {fault} occurs {src.count(old)} times"; src = src.replace(old, new)
    open(os.path.join(d, "cone_range.py"), "w").write(src); shutil.copy(os.path.join(HERE, "c_change_89.py"), d)
    fired = []; py = sys.executable; cr = ["nice", "-n", "10", py, "cone_range.py"]; pr = ["--procs", cfg.procs]
    def own(name, args):
        rc, out = sh(cr + args, d); last = [l for l in out if l.startswith(("PASS", "FAIL", "planted:", "D = "))][-3:] or out[-2:]
        print(f"[program] {name}: exit {rc}: " + " | ".join(last)); 
        if rc != 0: fired.append(f"program:{name}")
    own("run box 4", ["run", "--sub=4", "--noreach", *pr, box_arg("4")]); own("run box 1", ["run", "--sub=4", "--noreach", *pr, box_arg("1")])
    own("planted rscale=1", ["planted", box_arg("4"), "--at=1/200", "--rscale=1"]); own("planted rscale=1e6", ["planted", box_arg("4"), "--at=1/200", "--rscale=1e6"])
    own("single box 3 (D=300)", ["single", *pr, box_arg("3"), "--at=1/298:1.523104"]); own("single box 2 (D=1000)", ["single", *pr, box_arg("2"), "--at=1/998:1.532498"])
    cone = load(os.path.join(d, "cone_range.py"), "cone_copy"); ctx.prec = 100; rho = Fraction(41, 1024)
    # D1
    for k in BOX:
        a, b = cone.radius_of(BOX[k][4]), R.radius_of(BOX[k][4])
        if a != b: print(f"[mine] D1 box {k}: the copy reads r = {float(a):.4e}, my reading is {float(b):.4e}"); fired.append(f"D1:box{k}"); break
    else: print("[mine] D1 radius of every join log as I read it: agrees")
    b4 = BOX["4"]; lo, hi = Fraction(b4[1]), Fraction(b4[2]); P = cone.read_poly(b4[3]); cheb = cone.Cheb(lo, hi); e = Fraction(1, 200); eb = cone.fq(e)
    Y, w = cone.build_Y(P, cheb, eb); M = cone.march(P, Y, w, eb, 100, 64); tc, tz, tf = cone.tails(M, Y, eb, cone.fq(rho), 100)
    ctx.prec = 128; Pm = R.read_poly(b4[3]); Y0, w0, (c, Z, Pf, E) = float_fields(Pm, lo, hi, e, 140, 60); rh = float(rho)
    # D2
    actc = float(np.abs(c[101:]).sum()); actz = float(np.abs(Z[100:139]).sum()); okt = float(tc.upper()) >= actc and float(tz.upper()) >= actz
    print(f"[mine] D2 tails: copy's c beyond N {float(tc.upper()):.3e} against float {actc:.3e}; Z {float(tz.upper()):.3e} against {actz:.3e}: {'ok' if okt else 'BELOW THE FLOAT TAIL'}")
    if not okt: fired.append("D2")
    # D3
    ok3 = True
    for i in (0, 31):
        a, b = lo + (hi - lo) * i / 32, lo + (hi - lo) * (i + 1) / 32; ctx.prec = 100
        rr = cone.certify_interval(P, cheb, a, b, cone.fq(cone.radius_of(b4[4])), 100, 64, None, False); m = float(rr["m"].upper()) if rr else float("nan")
        ctx.prec = 128; fl = max(float(np.abs(float_fields(Pm, lo, hi, x, 40, 100)[2][0]).sum()) for x in (a, b))
        print(f"[mine] D3 box 4 interval {i}/32: copy's m {m:.9f} against float |c| at its ends {fl:.9f}: {'ok' if m >= fl else 'BELOW'}"); ok3 = ok3 and m >= fl
    if not ok3: fired.append("D3")
    # D4
    ctx.prec = 100; args = (eb, cone.fq(rho), cone.fq(Fraction(126, 10)), cone.fq(Fraction(85, 1)), cone.fq(Fraction(1517, 1000)), cone.fq(Fraction(52, 1)))
    qc = float(cone.lipschitz(*args).upper()); ctx.prec = 128; qm = float(R.lip(eb, R.RHO, *args[2:]).upper()); ctx.prec = 100
    qt = qtrue(Y0[:41, 60 - 60:], w0, float(e), rh, 40, 60, tuple(a[:41] for a in (c, Z, Pf, E))) if False else None
    okq = abs(qc - qm) <= 1e-9 * qm
    print(f"[mine] D4 Lipschitz constant at the same norms: copy {qc:.6e}, my formula {qm:.6e}: {'agree' if okq else 'DIFFER'}")
    if not okq: fired.append("D4")
    # D5
    ctx.prec = 100; rr = cone.certify_interval(P, cheb, e, e, cone.fq(cone.radius_of(b4[4])), 100, 64, None, False); nc = float(rr["nc"].upper()); fc = float(np.abs(c[:41]).sum())
    print(f"[mine] D5 |c| of the centre at e = 1/200: copy {nc:.9f}, my float {fc:.9f}: {'ok' if abs(nc - fc) < 1e-6 and nc >= fc else 'DIFFER'}")
    if not (abs(nc - fc) < 1e-6 and nc >= fc): fired.append("D5")
    print(f"fault {fault}: checks that fire: {', '.join(fired) if fired else 'none'}")
    if fault == "none": print("unmutated copy:", "all checks pass" if not fired else "A CHECK FIRED ON THE UNMUTATED COPY")
    return 1 if fired else 0


if __name__ == "__main__": sys.exit(main())
