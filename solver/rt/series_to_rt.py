#!/usr/bin/env python3
"""series_to_rt.py: a center-series state (ladder_newton_n.cpp's text) as a start for the shooting solver of RT's equations (#1326).

    series_to_rt.py STATE.txt D OUT.rts [--grid=128] [--M=96] [--nodes=0.07,0.2,...,0.9] [--cut=N] [--mutate=lam|n|w]      exit 1 when a check of the map fails

Three maps, each with its own checks: solver/inner_conv/series_to_grid.py (the light cone's clock; --grid points in time), form S to form A (a from its
constraint, the formula of hp/form_s.py's s_to_a, which needs the compiled kernel to import) and rt_shoot_map.py (RT's null coordinates).  The files of the
first two stay beside OUT as OUT.grid.npz and OUT.A.npz.  Without --grid the maps run again on 192 and 256 points while the light rays' equations are
off by more than the last map's bar on the grid.  One thread, one to two minutes a map.  On x86 the last map runs in 64-bit long doubles, on arm64 in
float64.  "harmonics to N kept" is how many harmonics of the state are above its own noise.
"""
import json
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
INNER = os.path.join(HERE, "..", "inner_conv")
sys.path.insert(0, INNER)
NODES = "0.07,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9"
RAY = 1e-11                                                             # rt_shoot_map.py's bar for the light rays on the grid


def series(path, D, dst):
    import ladder_n as L
    from conv_v import ConvV
    M, J, a, w, Y, Z = L.read(path)
    s = ConvV(M, J, a, 1 / (float(D) - 2))
    np.savez(dst, M=M, J=J, a=a, e=s.e, x=s.pack(L.turn(Y, np.pi / 2), L.turn(Z, np.pi / 2), w), D=float(D))
    return 2 * np.pi / w


def layout(D, dst, M=48):
    """a form S file that gives series_to_grid.py its nodes, its orders and the phase of p1; no solution"""
    x = [0.07, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8]
    z = np.zeros(3 * M * (len(x) + 1) + 1)
    z[:M] = np.cos(np.pi * np.arange(M) / M)
    np.savez(dst, zh=z, meta=json.dumps(dict(D=float(D), D_str=D, M=M, nodes=x, kt=36, kc=400, ks=1100, form="S", hmob=8.0)))


def form_a(src, dst):
    f = np.load(src, allow_pickle=True)
    m, z = json.loads(str(f["meta"])), f["zh"]
    M, x, D = int(m["M"]), m["nodes"], float(m["D"])
    om = 2 * np.pi / z[-1]
    k = 2 * np.fft.fftfreq(M, 1 / M)
    if M % 2 == 0: k[M // 2] = 0
    De = np.real(np.fft.ifft(1j * k[:, None] * np.fft.fft(np.eye(M), axis=0), axis=0))

    def a_of(q): return 1 / np.sqrt(1 + np.linalg.solve(om * De - np.diag(D - 3 + q), q))

    out = [z[:2 * M]]
    for i, xi in enumerate(x):
        p, mi, c = z[2 * M + 3 * M * i:2 * M + 3 * M * (i + 1)].reshape(3, M)
        out += [p, mi, a_of(((xi - c) * p * p + (xi + c) * mi * mi) / xi), c]
    h = z[2 * M + 3 * M * len(x):-1]
    za = np.concatenate(out + [h, a_of(2 * h * h), z[-1:]])
    np.savez(dst, zh=za, zl=np.zeros_like(za), meta=json.dumps(dict(D=D, D_str=m["D_str"], M=M, nodes=x, kt=m["kt"], kc=m["kc"], ks=m["ks"], form="A", source="series_to_rt.py")))


def main(state, D, out, kw):
    b = out[:-4] if out.endswith(".rts") else out
    print(f"{state}: D {D} Delta {series(state, D, b + '.series.npz'):.13f}", flush=True)
    layout(D, b + ".like.npz")
    for grid in [kw["grid"]] if "grid" in kw else [128, 192, 256]:
        code, ray = maps(D, b, out, grid, kw)
        if code == 0 or ray is None or ray <= RAY: break
    for s in (".series.npz", ".like.npz"): os.remove(b + s)
    return code


def maps(D, b, out, grid, kw):
    """the maps on `grid` points in time: the exit code, and the largest residual of the light rays on the grid"""
    ray = None
    for cmd in ([os.path.join(INNER, "series_to_grid.py"), "make", b + ".series.npz", b + ".like.npz", b + ".grid.npz", f"--M={grid}"], None,
                [os.path.join(HERE, "rt_shoot_map.py"), b + ".A.npz", out, f"--M={kw.get('M', 96)}", f"--nodes={kw.get('nodes', NODES)}"]
                + [f"--{k}={kw[k]}" for k in ("cut", "bits", "mutate") if k in kw]):
        if cmd is None: form_a(b + ".grid.npz", b + ".A.npz"); continue
        r = subprocess.run([sys.executable, *cmd], stdout=subprocess.PIPE, text=True, env={**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1"})
        print(r.stdout, end="", flush=True)
        found = re.search(r"light-ray equations (\S+) on the grid", r.stdout)
        ray = float(found[1]) if found else ray
        if r.returncode: return r.returncode, ray
    return 0, ray


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    if len(args) != 3: sys.exit(__doc__)
    sys.exit(main(*args, dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))))
