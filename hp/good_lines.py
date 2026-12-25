#!/usr/bin/env python3
"""Lines on which form A can be integrated: closed curves omega x_theta = x - lam c(theta, x), one through each x0 (#1326).

    python3 good_lines.py read STATE.npz FIELD.npz [--span=0.035,0.7] [--n=240]    c on a grid, from a form A state (hp's kernel)
    python3 good_lines.py check FIELD.npz [--lines=OUT.npz] [--mutate=straight|cross]    exit 1 if a line leaves the light cone or two cross
    python3 good_lines.py made OUT.npz [--closed]                                  a made field with c < x on a patch; --closed puts a closed ingoing ray inside

On such a curve x - c - omega x_theta = -(1 - lam) c and x + c - omega x_theta = (1 + lam) c, so it is timelike for |lam| < 1.
Exactly one lam in (0, 1) closes the curve through x0 when no ingoing ray inside x < 1 closes after one period.
"""
import sys

import numpy as np
from numpy.fft import irfft, rfft

args = [a for a in sys.argv[1:] if not a.startswith("--")]
kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
READS = 120         # c is read at this many points of x at least


def read():
    save = sys.argv
    sys.argv = ["tilt_span.py", "none"]
    import tilt_span as t
    sys.argv = save
    from hpkernel.driver import load
    zh, zl, meta = load(args[1])
    meta.setdefault("D_str", str(meta["D"]))
    M, z = meta["M"], zh + zl
    s = t.solver(meta)
    if meta.get("segs"):
        s.set_segs(meta["segs"])
    L = t.Lines(s, zh, zl, meta)
    a, b = (float(v) for v in kw["span"].split(",")) if "span" in kw else (meta["nodes"][0], meta["nodes"][-1])
    xi = np.linspace(a, b, max(READS, int(kw.get("n", 240))))
    np.savez(args[2], xi=xi, c=np.array([L.at(np.full(M, v))[3] for v in xi]), h=meta.get("h", np.zeros(M)), valley=meta.get("valley", [0, 0]),
             omega=2 * np.pi / z[-1], M=M, D=meta["D_str"])
    return 0


def made():
    M, d = 128, 1.75 if "closed" in kw else 1.0
    th, xi = np.pi * np.arange(M) / M, np.linspace(0.02, 1, 300)
    dip = 0.22 * d * np.exp(-((xi - 0.4) / 0.12) ** 2)
    np.savez(args[1], xi=xi, c=(0.55 + 0.45 * xi)[:, None] - dip[:, None] * (1 + 0.8 * np.cos(2 * th)), h=np.zeros(M), valley=[0, 0], omega=2.0, M=M, D="made")
    return 0


def check():
    f = np.load(args[1])
    M, w, xi, c, (b0, b1) = int(f["M"]), float(f["omega"]), f["xi"], f["c"], f["valley"]
    s = np.clip((xi - b0) / (b1 - b0), 0, 1) if b1 > b0 else 0 * xi
    X = xi[:, None] + np.outer(16 * s ** 2 * (1 - s) ** 2, f["h"])
    N = 4 * M                                                          # fine angles over c's period pi, two to a step
    H = 2 * np.pi / N
    half = np.r_[np.ones(M // 2), 0.5]
    fine = lambda a: irfft(np.pad(rfft(a, axis=1) * half, ((0, 0), (0, N // 2 - M // 2))), N, axis=1) * N / M  # noqa: E731
    Xf, cf = fine(X), fine(c)
    cone = lambda j, x: np.interp(x, Xf[:, j % N], cf[:, j % N])  # noqa: E731

    def run(x0, lam):
        x, out = np.array(x0, float), [np.array(x0, float)]
        g = lambda j, x: (x - lam * cone(j, x)) / w  # noqa: E731
        for j in range(0, N, 2):
            k1 = g(j, x); k2 = g(j + 1, x + H / 2 * k1); k3 = g(j + 1, x + H / 2 * k2); k4 = g(j + 2, x + H * k3)
            x = np.clip(x + H / 6 * (k1 + 2 * k2 + 2 * k3 + k4), 0.2 * xi[0], 1.5 * xi[-1])
            out.append(x.copy())
        return np.array(out)

    x0 = np.linspace(1.35 * xi[0], 0.8 * xi[-1], 80) if b1 <= b0 else np.linspace(xi[0] + 0.05 * (xi[-1] - xi[0]), xi[-1] - 0.05 * (xi[-1] - xi[0]), 60)
    shrink = (run(x0, np.ones_like(x0))[-1] / x0).max()
    lo, hi = np.zeros_like(x0), np.ones_like(x0)
    for _ in range(50):
        mid = (lo + hi) / 2
        up = run(x0, mid)[-1] > x0
        lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
    lam = (lo + hi) / 2
    P = run(x0, lam) if kw.get("mutate") != "straight" else np.repeat(x0[None], N // 2 + 1, 0)
    if kw.get("mutate") == "cross":
        P[:, [40, 41]] = P[:, [41, 40]]
    keep = (P.min(0) > X.max(1)[0]) & (P.max(0) < X.min(1)[-1])
    P, lam = P[:, keep], lam[keep]
    cc = np.array([cone(2 * i, x) for i, x in enumerate(P[:-1])])
    xt = np.gradient(np.vstack([P[-2], P, P[1]]), H, axis=0)[1:-2]
    slow, fast = ((cc - P[:-1] + w * xt) / cc).min(), ((cc + P[:-1] - w * xt) / cc).min()
    here = (xi > P.min()) & (xi < P.max())
    ordered, shut = bool((np.diff(P, axis=1) > 0).all()), np.abs(P[-1] - P[0]).max()
    print(f"D {f['D']}: an ingoing ray's x after one period of c is at most {shrink:.4f} of its start")
    print(f"least (c - x)/c: {((c - X) / c)[here].min():.4f} on lines of constant x, {slow:.4f} on the {P.shape[1]} curves (other family {fast:.4f}); lam {lam.min():.3f} to {lam.max():.3f}")
    print(f"closed to {shut:.1e}, {'none cross' if ordered else 'SOME CROSS'}; largest |split - (1 - lam)| {np.abs((cc - P[:-1] + w * xt) / cc - (1 - lam)).max():.1e}")
    if "lines" in kw:
        np.savez(kw["lines"], theta=np.arange(N // 2 + 1) * H, x=P, lam=lam)
    ok = slow > 0 and fast > 0 and ordered and shut < 1e-9 and shrink < 1
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(dict(read=read, made=made, check=check)[args[0]]())
