#!/usr/bin/env python3
"""ladder_n.py: states of conv_v.py to and from ladder_newton_n.cpp's text files, its solves, and the check of a returned state (#1326).

    ladder_n.py from STATE.npz OUT.txt [--M=M] [--J=J] [--a=A]     a conv_v.py state as a text start: Y_(0,1) turned real, the series padded or re-expanded
    ladder_n.py solve IN.txt OUT.npz D [--exe=PATH] [--threads=1]  ladder_newton_n at n = D - 2 (D may be inf); the state is written in conv_v.py's form
    ladder_n.py residual STATE.npz...                              each state in conv_v.py's equations, which share no code with ladder_newton_n; exit 1 above 1e-10
The text of a solved state stays beside OUT.npz as OUT.txt, with all its digits."""
import os
import re
import subprocess
import sys
import time

import numpy as np

from conv_v import ConvV, revar


def read(p):
    t = open(p).read().split(); M, J, a = int(t[0]), int(t[1]), float(t[2]); K = (M + 1) // 2; x = np.array(t[4:], float).reshape(J + 1, 2, K, 2)
    return M, J, a, float(t[3]), x[:, 0, :, 0] + 1j * x[:, 0, :, 1], x[:, 1, :, 0] + 1j * x[:, 1, :, 1]


def write(p, M, J, a, w, Y, Z):
    x = np.stack([Y, Z], 1); x = np.stack([x.real, x.imag], -1).ravel()
    with open(p, "w") as f: f.write(f"{M} {J} {float(a)!r}\n{float(w)!r}\n" + "\n".join(map(repr, x.tolist())) + "\n")


def fit(F, M, J):
    P = np.zeros((J + 1, (M + 1) // 2), complex); j, k = min(J + 1, len(F)), min(P.shape[1], F.shape[1]); P[:j, :k] = F[:j, :k]; return P


def growth(line):
    """decades of growth that the solver's eliminations took out; a J is too small for a row below 75"""
    return float(re.search(r"over ([0-9]+) decades", line)[1])


def turn(F, q):
    return F * np.exp(1j * q * (2 * np.arange(F.shape[1]) + 1))


def start(path, out, M=None, J=None, a=None):
    z = np.load(path); s = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); Y, Z, w = s.unpack(z["x"]); Y, Z = Y[:, s.o[s.p]], Z[:, s.o[s.p]]
    M, J, a = M or s.M, J or s.J, a or s.a
    if a != s.a: Y, Z = revar(Y, s.a, a, J), revar(Z, s.a, a, J)
    q = -np.angle(Y[0, 0]); Y, Z = fit(turn(Y, q), M, J), fit(turn(Z, q), M, J); Y[0, 0] = abs(Y[0, 0]); write(out, M, J, a, w, Y, Z)


def solve(src, dst, D, exe, threads=int(os.environ.get("LADDER_THREADS", 4))):
    """the solved state as conv_v.py's npz at dst; returns the program's exit code, its last line and the seconds"""
    n = "0" if D == "inf" else repr(float(D) - 2); txt = dst[:-4] + ".txt"; t = time.time()
    with open(src) as f: M = int(f.read(16).split()[0])
    for bits in (("3", "8") if M >= 29 else ("", "3", "8")):           # more integer words (ladder_newton_e3: -DFL=4 -DIL=3, _e8: -DFL=6 -DIL=4) on overflow
        if not os.path.exists(exe + bits): continue
        r = subprocess.run(["nice", "-n", "10", exe + bits, src, txt + ".part", n, "0", str(threads), "20"], capture_output=True, text=True)
        if r.returncode not in (1, 3) or not ("too large" in r.stdout or "overflow" in r.stdout): break
    sec = time.time() - t; out = r.stdout.strip().splitlines()
    if r.returncode: return r.returncode, "\n".join(out[-8:]), sec
    os.replace(txt + ".part", txt); M, J, a, w, Y, Z = read(txt); s = ConvV(M, J, a, 0.0 if D == "inf" else 1 / (float(D) - 2))
    np.savez(dst, M=M, J=J, a=a, e=s.e, x=s.pack(turn(Y, np.pi / 2), turn(Z, np.pi / 2), w)); return 0, f"{len(out) - 1} steps; " + "  ".join(out[-2:]), sec


def residual(path):
    z = np.load(path); s = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); return s, z["x"], np.abs(s.res(z["x"])).max()


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    exe = kw.get("exe", os.path.expanduser("~/Source/out-1326n9/bin/ladder_newton_e"))
    if a[0] == "from": start(a[1], a[2], int(kw["M"]) if "M" in kw else None, int(kw["J"]) if "J" in kw else None, float(kw["a"]) if "a" in kw else None)
    elif a[0] == "solve": rc, line, sec = solve(a[1], a[2], a[3], exe, int(kw.get("threads", 4))); print(line, f"  {sec:.0f} s, exit {rc}"); sys.exit(rc)
    elif a[0] == "residual":
        bad = 0
        for p in a[1:]:
            s, x, r = residual(p); bad += not r < 1e-10; y = x.copy(); y[:s.n // 2] *= 1 + 1e-6; h = s.report(x)
            print(f"{os.path.basename(p):28s} D {'inf' if s.e == 0 else round(2 + 1 / s.e, 6)} M {s.M} J {s.J}  Delta {h['Delta']:.12f}  largest residual by conv_v.py {r:.1e}   (Y off by 1e-6: {np.abs(s.res(y)).max():.1e})", flush=True)
        sys.exit(bad > 0)
