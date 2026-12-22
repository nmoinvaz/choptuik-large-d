"""A circle |x| = R of complex amplitude in independent sectors (#363, proof/P5_scope.md 7).

Sector j of K goes from x = 1 along |x| = 1 to angle phi_j = 2 pi j/K, out along that ray to R, then along |x| = R to phi_{j+1}.
Its end must be the start of sector j + 1: the K junctions together say that the tuned family and S_1 are single-valued on the circle.
Every accepted step passes complex_amp.continue_path's tests and one on S_1 itself (late-order read): |ln S_1 minus its linear
extrapolation| <= SJUMP, since a move of F_3 by 1e-3 can already be another root of the tuning equations at |x| ~ 10.

    python3 complex_amp_rays.py run R K J DIR [--dx=0.12]       sector J -> DIR/sector_R<R>_K<K>_<J>.jsonl
    python3 complex_amp_rays.py join R K DIR [--mutate=swap]    the junctions, sup |S_1|, sup |G|, the Cauchy coefficients; exit 1 on a miss
--mutate=swap exchanges F_3 and F_-3 at the end of sector 0: join must fail.
"""
import json
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import complex_amp as C             # noqa: E402
import complex_amp_forecast as F    # noqa: E402
import complex_amp_late as L        # noqa: E402

M = 3
SJUMP = 0.7
BAR_F, BAR_S = 1e-6, 1e-2


def S_of(x, u):
    A = np.sqrt(complex(x))
    return L.S1_late(C.Fh_make(A, {3: (u[0] * A, u[1] * A)}, M), M, 1.0)


def walk(T, state, target_x, dx_max, log, out, stage):
    """from state's last point to target_x(1), t in [0, 1], in steps of at most dx_max in |x|, halved on a failed step"""
    t, h = 0.0, None
    length = abs(np.diff([complex(target_x(s)) for s in np.linspace(0, 1, 65)])).sum()
    halv = 0
    while t < 1 - 1e-12:
        h = min(h or dx_max / length, dx_max / length, 1 - t)
        x = complex(target_x(t + h))
        A = np.sqrt(x)
        guess = {nu: (p[0] * A, p[1] * A) for nu, p in C.extrapolate(state["u"], x).items()}
        t0, n0 = time.time(), C.NEV[0]
        why = ""
        try:
            v, r, bad = T.tune(A, guess, C.r1_of(x))
            u = {nu: (p[0] / A, p[1] / A) for nu, p in v.items()}
            S, sp = S_of(x, u[3])
            jump = max(abs(v[3][c] - guess[3][c]) / abs(guess[3][c]) for c in (0, 1)) if len(state["u"]) >= 3 else 0.0
            sj = 0.0
            if len(state["S"]) >= 2:
                (xa, Sa), (xb, Sb) = state["S"][-2:]
                sj = abs(np.log(S / Sb) - np.log(Sb / Sa) * (x - xb) / (xb - xa))
            why = (f"rho {bad:.1e}" if not bad < 1e-6 else f"F_3 jumped {jump:.1e}" if jump > C.JUMP else f"ln S_1 jumped {sj:.2f}" if sj > SJUMP else "")
        except Exception as e:                                       # noqa: BLE001
            why = repr(e)[:120]
        if why:
            halv += 1
            log(f"   halving at {stage} t {t + h:.5f} x {x:.4f}: {why} ({halv})")
            if halv > 8:
                raise SystemExit(f"FAIL: more than 8 halvings in a row at x {x:.5f} ({stage}): {why}")
            T.Jd.clear()
            h /= 2
            continue
        halv = 0
        t += h
        h *= 1.5
        state["u"] = (state["u"] + [(x, u)])[-12:]
        state["S"] = (state["S"] + [(x, S)])[-2:]
        c2 = lambda z: [float(z.real), float(z.imag)]
        out.write(json.dumps(dict(stage=stage, t=t, x=c2(x), u=[c2(u[3][0]), c2(u[3][1])], S=c2(S), spread=sp, rho=float(bad),
                                  evals=C.NEV[0] - n0, sec=round(time.time() - t0, 2))) + "\n")
        out.flush()
    return state


def run(R, K, j, d, dx):
    phi0, phi1 = 2 * np.pi * j / K, 2 * np.pi * (j + 1) / K
    T = C.Tuner(M, 1.0)
    log = lambda s: print(s, flush=True)
    v, r, bad = T.tune(1.0 + 0j, C.seed_v(1.0 + 0j, M))
    state = {"u": [(1.0 + 0j, dict(v))], "S": []}
    with open(os.path.join(d, f"sector_R{R:g}_K{K}_{j}.jsonl"), "w") as out:
        if j:
            walk(T, state, lambda t: np.exp(1j * phi0 * t), 0.25, log, out, "unit")
        e = np.exp(1j * phi0)
        for a, b, h in ((1.0, min(5.0, R), 0.25), (5.0, R, dx)):
            if b > a:
                walk(T, state, lambda t: e * (a + (b - a) * t), h, log, out, "ray")
        n = max(1, int(np.ceil((phi1 - phi0) * R / dx)))
        n = 1 << int(np.ceil(np.log2(n)))                     # the arc's grid, the same power of two in every sector
        for k in range(n):
            p0, p1 = phi0 + (phi1 - phi0) * k / n, phi0 + (phi1 - phi0) * (k + 1) / n
            walk(T, state, lambda t: R * np.exp(1j * (p0 + (p1 - p0) * t)), dx, log, out, f"arc {k + 1}/{n}")
    log(f"SECTOR {j} DONE: {C.NEV[0]} residuals, {time.time() - C.T0:.0f} s")


def join(R, K, d, mutate=""):
    c = lambda z: complex(*z)
    recs = [[json.loads(l) for l in open(os.path.join(d, f"sector_R{R:g}_K{K}_{j}.jsonl"))] for j in range(K)]
    ends, starts, grid = [], [], []
    for r in recs:
        arc = [q for q in r if q["stage"].startswith("arc")]
        n = int(arc[0]["stage"].split("/")[1])
        on = [q for q in arc if q["t"] > 1 - 1e-9]
        if len(on) != n:
            raise SystemExit(f"FAIL: a sector has {len(on)} of its {n} arc points")
        starts.append([q for q in r if q["stage"] == "ray"][-1])
        ends.append(on[-1])
        grid += [starts[-1]] + on[:-1]
    ok = True
    for j in range(K):
        a, b = ends[j], starts[(j + 1) % K]
        ua = a["u"][::-1] if mutate == "swap" and j == 0 else a["u"]
        dF = max(abs(c(p) - c(q)) / abs(c(q)) for p, q in zip(ua, b["u"]))
        dS = abs(c(a["S"]) - c(b["S"])) / abs(c(b["S"]))
        good = dF < BAR_F and dS < BAR_S
        ok &= good
        print(f"junction {j}: x {c(b['x']):.4f}  F_+-3 {dF:.1e} (bar {BAR_F:.0e})  S_1 {dS:.1e} (bar {BAR_S:.0e})  {'agree' if good else 'MISS'}")
    x, S = np.array([c(q["x"]) for q in grid]), np.array([c(q["S"]) for q in grid])
    N = len(x)
    sig = C.sigma_series()
    G = np.abs(S * np.exp(-F.KBAR * x))
    ck = np.fft.fft(S) / N
    dev = " ".join(f"{abs(ck[k] / R ** k - sig[k]) / abs(sig[k]):.1e}" for k in range(13))
    al = 2.6e-3 * (1 - F.X0 / R) / (F.X0 / R) ** 23 if R > F.X0 else float("nan")
    out = dict(R=R, K=K, N=N, sup_S=float(np.abs(S).max()), arg_S=float(np.angle(x[np.abs(S).argmax()])), sup_G=float(G.max()),
               arg_G=float(np.angle(x[G.argmax()])), allowed_G_K22=al, winding=round(float(np.angle(np.roll(S, -1) / S).sum() / (2 * np.pi)), 6),
               c_neg_max=float(max(abs(ck[-k]) for k in range(1, min(32, N // 2))) / np.abs(S).max()),
               rho_max=max(q["rho"] for q in grid), spread_max=float(max(q["spread"] / abs(c(q["S"])) for q in grid)))
    print(json.dumps(out))
    print("c_k against the stored sigma_k, k = 0..12:", dev)
    print("CIRCLE CLOSES" if ok else "FAIL: a junction misses")
    return ok


if __name__ == "__main__":
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    if pos[0] == "run":
        run(float(pos[1]), int(pos[2]), int(pos[3]), pos[4], float(opt.get("dx", 0.12)))
    else:
        sys.exit(0 if join(float(pos[1]), int(pos[2]), pos[3], opt.get("mutate", "")) else 1)
