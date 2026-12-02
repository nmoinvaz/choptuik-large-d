"""G0 of hp/trackb2/PLAN.md (#1148): the nearest singularities of form S's centre series, in z = x^2.

For each state: the centre series (b2lib.centre_series, arb) to order K at two precisions, P and P + 512 bits; a
coefficient is used only where the two midpoints agree to 1e-30 relative. The odd field p gives u(z) = p(x)/x =
sum_j p_(2j+1) z^j on the lane with the largest |p1|; the even field c gives c(z) = sum_j c_(2j) z^j.

  - root test: |z_s| = exp(-s), s the least-squares slope of ln max_lanes |u_j| over the last half of the trusted j;
  - Pade [L/L] (mpmath.pade, L = 20, 30, 40) of u and of c: the upper pole nearest 0, its modulus and argument;
  - type, fixed before the run: "pole" if that pole moves by less than 1e-8 relative from L = 30 to L = 40 and fewer
    than 3 Pade poles lie in the sector |arg z - arg z_s| < 0.15, |z_s| < |z| < 3 |z_s|; otherwise "branch".

Decision (PLAN.md G0): a pole, or arg z_s outside (pi/2, 5 pi/8]: phi0 = 5 pi/8; a branch point inside that range:
phi0 = (pi/2 + arg z_s)/2; a branch point within 0.05 rad of pi/2: stop.

Control --mutate=plant: u_j of (1 - z/z_p)^(-1/2), z_p = 3 e^(1.7 i), through the same root test, Pade and
classifier; it must report |z_p|, arg z_p to 1% and "branch", else exit 1. --mutate=pole plants 1/(1 - z/z_p) + e^(z/2)
(not in the plan; a check that the classifier can say "pole").

    python3 g0_sing.py STATE.npz [STATE.npz ...] [--K 200] [--P 1536] [--out DIR] [--mutate=plant|pole]

Exit status 1 when a check fails.
"""
import json
import math
import sys
import time

import mpmath as mp
import numpy as np
from flint import arb

import b2lib as L


def opts(argv):
    o, pos = {}, []
    for a in argv:
        if a.startswith("--"):
            k, _, v = a[2:].partition("=")
            o[k] = v
        else:
            pos.append(a)
    return o, pos


def root_test(u):
    """|z_s| from the slope of ln|u_j| over the last half of the j with u_j != 0"""
    js = [j for j in range(len(u)) if u[j] != 0]
    js = js[len(js) // 2:]
    if len(js) < 4:
        return float("nan")
    y = np.array([float(mp.log(abs(u[j]))) for j in js])
    s = np.polyfit(np.array(js, float), y, 1)[0]
    return math.exp(-s)


def pade_poles(u, Lp):
    try:
        p, q = mp.pade(u[:2 * Lp + 1], Lp, Lp)
    except ZeroDivisionError:
        return None
    # q is in increasing powers; polyroots wants decreasing
    while abs(q[-1]) == 0:
        q = q[:-1]
    return mp.polyroots(q[::-1], maxsteps=400, extraprec=600)


def nearest_upper(poles):
    up = [z for z in poles if mp.im(z) > 0]
    return min(up, key=abs) if up else None


def classify(u, tag):
    """root test, Pade poles at L = 20, 30, 40, and the type"""
    out = dict(tag=tag, R_root=root_test(u))
    near = {}
    allp = {}
    for Lp in (20, 30, 40):
        if 2 * Lp + 1 > len(u):
            continue
        pl = pade_poles(u, Lp)
        if pl is None:
            out["pade_L%d" % Lp] = "singular"
            continue
        allp[Lp] = pl
        zs = nearest_upper(pl)
        near[Lp] = zs
        out["pade_L%d" % Lp] = None if zs is None else [float(abs(zs)), float(mp.arg(zs))]
    if near.get(40) is None or near.get(30) is None:
        out["type"] = "undetermined"
        return out
    zs = near[40]
    move = float(abs(near[40] - near[30]) / abs(near[40]))
    a0 = mp.arg(zs)
    cnt = sum(1 for z in allp[40] if abs(mp.arg(z) - a0) < 0.15 and abs(zs) < abs(z) < 3 * abs(zs))
    out.update(z_s=[float(abs(zs)), float(a0)], move_30_40=move, n_sector=cnt,
               type="pole" if (move < 1e-8 and cnt < 3) else "branch")
    return out


def decide(c):
    if c["type"] == "undetermined":
        return dict(phi0=None, stop=True, why="undetermined")
    r, a = c["z_s"]
    inside = math.pi / 2 < a <= 5 * math.pi / 8
    if c["type"] == "pole" or not inside:
        return dict(phi0=5 * math.pi / 8, stop=False, why="pole or outside (pi/2, 5pi/8]")
    if a - math.pi / 2 < 0.05:
        return dict(phi0=None, stop=True, why="branch within 0.05 rad of pi/2")
    return dict(phi0=(math.pi / 2 + a) / 2, stop=False, why="branch inside (pi/2, 5pi/8]")


def series_from_state(path, K, P):
    out = {}
    for bits in (P, P + 512):
        L.set_prec(bits)
        mt, z = L.load_state(path)
        M = int(mt["M"])
        n = arb(mt["D_str"]) - 2
        om = 2 * arb.pi() / z[-1]
        F = L.centre_series(z[:M], z[M:2 * M], om, n, M, K)
        out[bits] = (mt, F)
    mt, F1 = out[P]
    _, F2 = out[P + 512]
    M = int(mt["M"])
    mp.mp.prec = P + 512
    lane = max(range(M), key=lambda i: abs(float(F2["p"][1, i].mid())))

    def trusted(f, ks):
        vals = []
        for k in ks:
            a = mp.mpf(F1[f][k, lane].mid().str(radius=False, more=True))
            b = mp.mpf(F2[f][k, lane].mid().str(radius=False, more=True))
            if b != 0 and abs(a - b) > 1e-30 * abs(b):
                break
            vals.append(b)
        return vals
    u = trusted("p", range(1, K + 1, 2))
    c = trusted("c", range(0, K + 1, 2))
    # the max over lanes for the root test
    umax = []
    for j, k in enumerate(range(1, 2 * len(u), 2)):
        umax.append(max(abs(mp.mpf(F2["p"][k, i].mid().str(radius=False, more=True))) for i in range(M)))
    return mt, lane, u, c, umax


def main():
    o, pos = opts(sys.argv[1:])
    K, P = int(o.get("K", "200")), int(o.get("P", "1536"))
    mut = o.get("mutate", "")
    outdir = o.get("out")
    mp.mp.prec = P + 512
    ok = True
    results = []
    t0 = time.time()
    if mut in ("plant", "pole"):
        zp = 3 * mp.expjpi(1.7 / mp.pi)
        if mut == "plant":
            u = [mp.rf(0.5, j) / mp.factorial(j) * zp ** (-j) for j in range(100)]
        else:
            u = [zp ** (-j) + mp.mpf(2) ** (-j) / mp.factorial(j) for j in range(100)]
        c = classify(u, "planted " + mut)
        c["R_root_from_max"] = root_test(u)
        print(json.dumps(c))
        r, a = c.get("z_s", [float("nan")] * 2)
        hit = abs(r - 3) < 0.03 and abs(a - 1.7) < 0.017
        want = "branch" if mut == "plant" else "pole"
        fired = hit and c["type"] == want
        print("control %s: |z| %.4f arg %.4f type %s -> %s" % (mut, r, a, c["type"], "FIRES (as required)" if fired
                                                                  else "DOES NOT FIRE"))
        sys.exit(0 if fired else 1)
    for path in pos:
        mt, lane, u, c, umax = series_from_state(path, K, P)
        D = float(mt["D"])
        cu = classify(u, "u = p/x")
        cc = classify(c, "c")
        cu["R_root_maxlanes"] = root_test(umax)
        dec = decide(cu)
        row = dict(state=path.rsplit("/", 1)[-1], D=D, n=D - 2, M=int(mt["M"]), K=K, P=P, lane=lane,
                   trusted_u=len(u), trusted_c=len(c), u=cu, c=cc, decision=dec,
                   xi2_s=(cu.get("z_s", [float("nan")])[0] / (D - 2)))
        print(json.dumps(row))
        ok &= not dec["stop"]
        results.append(row)
    print("G0 %.1f s: %s" % (time.time() - t0, "PASS (no stop)" if ok else "STOP"))
    if outdir:
        with open(outdir + "/g0_sing.json", "w") as f:
            json.dump(results, f, indent=1)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
