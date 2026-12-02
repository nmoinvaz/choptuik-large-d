"""Post-hoc diagnostics of G0 (#1148), written after g0_sing.py's run: not part of PLAN.md's pre-registered G0.

g0_sing.py's nearest Pade poles moved 11-49% from L 30 to L 40 and sat inside the root-test radius. This script asks
whether they are Froissart doublets (spurious pole-zero pairs) and how the root test depends on its window and lane.

  dump:   python3 g0_diag.py dump STATE.npz [...] --out DIR [--K 200] [--P 1536]
          the centre series' u_j = p_(2j+1) and c_j = c_(2j) on every lane, kept where P and P + 512 bits agree to
          1e-30 relative on every lane; written to DIR/<state>.coef.json (40 digits)
  diag:   python3 g0_diag.py diag DIR/<state>.coef.json [...] [--lanes=i,j,...]
          per lane: root-test radius |z_s| over j in [25,50), [50,75), [75,100); Pade [L/L], L = 30, 40, 49, of u:
          the upper poles whose nearest Pade zero is farther than tol_F |pole| (tol_F = 1e-4) and whose residue is above
          1e-20 of max|u|, nearest first. Control --mutate=plant runs the same on (1 - z/z_p)^(-1/2) + 1/(1 - z/z_q)
          with z_p = 3 e^(1.7 i), z_q = 2 e^(1.2 i): the doublet filter must keep z_q as the nearest pole.
"""
import json
import sys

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


def dump(paths, K, P, outdir):
    for path in paths:
        F = {}
        for bits in (P, P + 512):
            L.set_prec(bits)
            mt, z = L.load_state(path)
            M = int(mt["M"])
            n = arb(mt["D_str"]) - 2
            F[bits] = L.centre_series(z[:M], z[M:2 * M], 2 * arb.pi() / z[-1], n, M, K)
        mp.mp.prec = P + 512
        g = lambda f, k, i, b: mp.mpf(F[b][f][k, i].mid().str(radius=False, more=True))  # noqa: E731
        out = dict(state=path.rsplit("/", 1)[-1], D=mt["D_str"], M=M, K=K, P=P, u=[], c=[])
        for f, ks, key in (("p", range(1, K + 1, 2), "u"), ("c", range(0, K + 1, 2), "c")):
            for k in ks:
                a = [g(f, k, i, P) for i in range(M)]
                b = [g(f, k, i, P + 512) for i in range(M)]
                scale = max(abs(v) for v in b)
                if scale == 0 or max(abs(x - y) for x, y in zip(a, b)) > 1e-30 * scale:
                    break
                out[key].append([mp.nstr(v, 40) for v in b])
        fn = "%s/%s.coef.json" % (outdir, out["state"].replace(".npz", ""))
        with open(fn, "w") as fh:
            json.dump(out, fh)
        print("wrote %s: %d u, %d c terms on %d lanes" % (fn, len(out["u"]), len(out["c"]), M))


def root(u, j0, j1):
    js = [j for j in range(j0, min(j1, len(u))) if u[j] != 0]
    if len(js) < 4:
        return float("nan")
    y = np.array([float(mp.log(abs(u[j]))) for j in js])
    return float(np.exp(-np.polyfit(np.array(js, float), y, 1)[0]))


def pade_filtered(u, Lp, tolF=1e-4):
    try:
        p, q = mp.pade(u[:2 * Lp + 1], Lp, Lp)
    except ZeroDivisionError:
        return None
    while abs(q[-1]) == 0:
        q = q[:-1]
    while abs(p[-1]) == 0:
        p = p[:-1]
    poles = mp.polyroots(q[::-1], maxsteps=400, extraprec=600)
    zeros = mp.polyroots(p[::-1], maxsteps=400, extraprec=600) if len(p) > 1 else []
    umax = max(abs(v) for v in u)
    dq = [k * q[k] for k in range(1, len(q))]
    keep = []
    for z in poles:
        if mp.im(z) <= 0:
            continue
        dz = min((abs(z - w) for w in zeros), default=mp.inf)
        res = abs(mp.polyval(p[::-1], z) / mp.polyval(dq[::-1], z))
        if dz > tolF * abs(z) and res > 1e-20 * umax:
            keep.append((float(abs(z)), float(mp.arg(z)), float(dz / abs(z)), float(res)))
    return sorted(keep)


def diag(u, tag):
    r = dict(tag=tag, root=[root(u, a, b) for a, b in ((25, 50), (50, 75), (75, 100))])
    for Lp in (30, 40, 49):
        if 2 * Lp + 1 <= len(u):
            k = pade_filtered(u, Lp)
            r["L%d" % Lp] = None if k is None else k[:3]
    return r


def main():
    o, pos = opts(sys.argv[1:])
    mode = pos[0]
    if mode == "dump":
        dump(pos[1:], int(o.get("K", "200")), int(o.get("P", "1536")), o["out"])
        return
    mp.mp.prec = 512
    if o.get("mutate") == "plant":
        zp, zq = 3 * mp.expj(1.7), 2 * mp.expj(1.2)
        # a real function, with conjugate pairs as on the lanes
        u = [mp.rf(0.5, j) / mp.factorial(j) * (zp ** (-j) + mp.conj(zp) ** (-j)) + zq ** (-j) + mp.conj(zq) ** (-j)
             for j in range(100)]
        u = [mp.re(v) for v in u]
        r = diag(u, "planted")
        print(json.dumps(r))
        near = r["L40"][0] if r.get("L40") else (float("nan"),) * 2
        fired = abs(near[0] - 2) < 0.02 and abs(near[1] - 1.2) < 0.012
        print("control plant: nearest kept pole |z| %.4f arg %.4f -> %s" % (near[0], near[1], "FIRES (as required)"
                                                                            if fired else "DOES NOT FIRE"))
        sys.exit(0 if fired else 1)
    for fn in pos[1:]:
        d = json.load(open(fn))
        M = d["M"]
        print("== %s D %s M %d: %d u terms" % (d["state"], d["D"], M, len(d["u"])))
        umax = [max(abs(mp.mpf(v)) for v in row) for row in d["u"]]
        print("  max over lanes: root", [round(x, 4) for x in diag(umax, "max")["root"]])
        lanes = [int(v) for v in o["lanes"].split(",")] if "lanes" in o else range(M)
        for i in lanes:
            u = [mp.mpf(row[i]) for row in d["u"]]
            r = diag(u, "lane %d" % i)
            print("  lane %2d root %s L30 %s L40 %s L49 %s" % (
                i, [round(x, 3) for x in r["root"]],
                *[None if r.get(k) is None else [(round(a, 3), round(b, 3)) for a, b, _, _ in r[k][:2]]
                  for k in ("L30", "L40", "L49")]))


if __name__ == "__main__":
    main()
