#!/usr/bin/env python3
"""light_and_waves.py: the leading test wave of angular number l on solution 1 in the coordinates of the light-ring pictures (notes/LIGHT_MOVIE.md, #1335).

    light_and_waves.py wave STATE.rts SAMPLE.npz L --out=FILE.npz [--xmin=0.002] [--nt=384] [--cfl=0.8]
    light_and_waves.py profile FILE.npz ...            light_and_waves_profile.csv: its mean size over half a period against xi, its growth in half a period, the largest size set to 1
    light_and_waves.py --check [--mutate=rate|place]   the stored rates against ring_waves_rates.csv and ring_waves_cause_rates.csv (1e-3), and at D = 3.3 the wave's highest point lies
                                                       between the stable and the unstable ring of light_movie_pair_one.csv or within 0.02 of the stable one; exit 1 on a miss

ring_waves.py solves the wave on the polar sample of the state (waves_higher.py sample).  Its complex eigenfunction is carried through half a period, and every slice of constant
polar time is taken back to the state's own coordinates (t, xi) by waves_higher.py's Slices, which also made the sample.  Written: P(xi, t), 2 pi periodic in t, with
    phi = Re[P(xi, t) exp(lambda T t / 2 pi - i l theta)],      T the half period in polar time.
The states are those of raw I1328-modes-sprite3 and I1335-ringsup-dh610."""
import os
import sys

ARGV, sys.argv = sys.argv, sys.argv[:1]                    # the wave programs read sys.argv when imported
import numpy as np  # noqa: E402
from scipy.interpolate import CubicSpline  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ring_waves as R  # noqa: E402
import waves_higher as H  # noqa: E402

KW = dict(a[2:].split("=", 1) for a in ARGV[1:] if a.startswith("--") and "=" in a)
ARGS = [a for a in ARGV[1:] if not a.startswith("--")]


def carry(g, v, nt):
    """the complex state v at nt equal times of a half period and at its end, by ring_waves.py's implicit step: (nt + 1, N)"""
    from scipy.linalg.lapack import dgbtrs
    g.nmap = nt * int(np.ceil(g.nmap / nt)); every = g.nmap // nt; g.bands(); N = g.N
    y = np.empty((6 * N, 2), order="F"); W, P = v[:N], v[N:]; out = [W.copy()]
    for f in range(3):
        for c, part in enumerate((np.real, np.imag)): y[2 * f::6, c], y[2 * f + 1::6, c] = part(W), part(P)
    for k in range(g.nmap):
        lu, piv = g.factor(k); y, info = dgbtrs(lu, g.kl, g.ku, y, piv, overwrite_b=1); assert info == 0
        for f in range(2): y[2 * f::6], y[2 * f + 1::6] = y[4::6], y[5::6]
        if (k + 1) % every == 0: out.append(y[4::6, 0] + 1j * y[4::6, 1])
    return np.array(out)


def cmd_wave():
    state, sample, l = ARGS[1], ARGS[2], int(ARGS[3]); nt = int(KW.get("nt", 384)); xmin = float(KW.get("xmin", 0.002)); bg = R.Bg(sample); dxi = min(0.02, 0.38 / l)
    out, g, Q = R.rates(bg, l, xmin, dxi, cfl=float(KW.get("cfl", 0.8)), order=6, B=16, iters=60, tol=1e-5, diss=5.0, sig0=50.0, nkeep=4); lam = complex(out[0]["re"], out[0]["im"]); v = out[0]["vec"]
    V = carry(g, v, nt); mu = np.vdot(V[0], V[-1]) / np.vdot(V[0], V[0]); lam = np.log(mu) / g.T; close = np.abs(V[-1] - mu * V[0]).max() / np.abs(V[-1]).max()
    print(f"D {bg.n + 2:.6f} l {l}: rate {lam.real:+.6f} {lam.imag:+.6f}i, half period {g.T:.6f}, factor {abs(mu):.4f}, the state comes back within {close:.1e}")
    sl = H.Slices(state, nt); assert abs(sl.D2 - g.T) < 1e-6, (sl.D2, g.T)
    xi = np.linspace(0.02, 1.0, 197); t = 2 * np.pi * np.arange(96) / 96; P = np.zeros((len(xi), len(t)), complex); tau = g.T * np.arange(nt) / nt; sp = [CubicSpline(g.xi, V[j]) for j in range(nt)]
    for i, s in enumerate(xi):
        x, _ = sl.direct(float(s)); T = sl.s.sol(float(s))[:nt]; lx = np.log(np.minimum(x, 1.0)); w = np.array([sp[j](max(lx[j], g.xi[0])) * np.exp(l * min(lx[j] - g.xi[0], 0.0)) for j in range(nt)])
        w = w * np.exp(-lam * g.T * T / (2 * np.pi)); assert np.all(np.diff(T) > 0); k = np.arange(-8, nt + 8); P[i] = CubicSpline(T[k % nt] + 2 * np.pi * (k // nt), w[k % nt])(T[0] + (t - T[0]) % (2 * np.pi))
    np.savez(KW["out"], P=P, xi=xi, t=t, lam=lam, T=g.T, D=bg.n + 2, l=l, close=close, mu=mu)
    for s in (0.25, 0.3, 0.35, 0.4, 0.45, 0.6, 0.9):
        p = P[np.argmin(abs(xi - s))]; ph = np.unwrap(np.angle(np.append(p, p[0]) * np.exp(1j * lam.imag * g.T * np.append(t, 2 * np.pi) / 2 / np.pi))); print(f"  xi {s:.2f}: mean size {np.abs(p).mean() / np.abs(P).mean(1).max():.4f}, turns per half period {(ph[-1] - ph[0]) / 2 / np.pi / l:+.4f}")
    m = np.abs(P).mean(1); print(f"  largest at xi {xi[m.argmax()]:.3f}; half of it from {xi[m > m.max() / 2][0]:.3f} to {xi[m > m.max() / 2][-1]:.3f}")


CSV, NEW = os.path.join(HERE, "light_and_waves_profile.csv"), lambda f: os.path.join(HERE, f)


def read(f):
    import csv
    return list(csv.DictReader(open(f, newline="", encoding="utf-8")))


def cmd_profile():
    rows = []
    for f in ARGS[1:]:
        z = np.load(f); m = np.abs(z["P"]).mean(1); m = m / m.max(); lam, T = complex(z["lam"]), float(z["T"])
        rows += [f"{float(z['D']):.6g},{int(z['l'])},{lam.real:.5f},{T:.5f},{np.exp(lam.real * T):.4f},{x:.3f},{v:.5f}" for x, v in zip(z["xi"][::2], m[::2])]
    with open(CSV, "w", newline="") as h: h.write("D,l,rate,half_period,factor,xi,size\n" + "\n".join(rows) + "\n")


def cmd_check():
    known = {}; bad = 0; mut = KW.get("mutate", "")
    for f in ("ring_waves_rates.csv", "ring_waves_cause_rates.csv"):
        for r in read(NEW(f)):
            if r.get("re") and r.get("rank", "1") == "1" and r.get("converged", "1") in ("1", "") and not r.get("mutate"): known.setdefault((round(float(r["D"]), 4), int(r["l"])), float(r["re"]))
    P = read(CSV); met = 0
    for D, l in dict.fromkeys((r["D"], r["l"]) for r in P):
        q = [r for r in P if (r["D"], r["l"]) == (D, l)]; rate = float(q[0]["rate"]) + (0.01 if mut == "rate" else 0); top = float(max(q, key=lambda r: float(r["size"]))["xi"]) + (0.2 if mut == "place" else 0)
        have = known.get((round(float(D), 4), int(l))); note = "no stored rate" if have is None else f"stored {have:+.5f}"; ok = have is None or abs(have - rate) < 1e-3; met += have is not None
        if abs(float(D) - 3.3) < 1e-6:
            ring = {k: float(next(r for r in read(NEW("light_movie_pair_one.csv")) if r["D"] == "3.3" and r["ring"] == k)["x"]) for k in ("inner", "outer")}; ok &= ring["inner"] - 0.02 < top < ring["outer"]
        bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} D {D} l {l}: rate {rate:+.5f}, {note}; highest at xi {top:.3f}, size on the light cone {float(q[-1]['size']):.3f}, factor {q[0]['factor']}")
    print("PASS" if not bad and met else "FAIL"); sys.exit(bool(bad) or not met)


if __name__ == "__main__":
    if "--check" in ARGV: cmd_check()
    elif ARGS[:1] and ARGS[0] in ("wave", "profile"): dict(wave=cmd_wave, profile=cmd_profile)[ARGS[0]]()
    else: sys.exit(__doc__)
