"""Step 4 of #1126: form S's horizon join with the slow band A_0 alone against the unfactored series.

The horizon block's rows of form S's residual are (multishoot 4.1.0 residual.rs block_rows, hp form_s.rs right_state)

    F_h = (p, m, c)_series(x_l) - (p, m, c)_z(last node),    p = (U + x_l V)/2,  m = (U - x_l V)/2,

with no row scale, at rows 3 M K .. 3 M (K + 1) of a K-node state and the last node's fields at 2 M + 3 M (K - 1).
The factored join F_fact sums the series of COEF (band0_s.py --coef: A_0's orders, any Moebius a) at t_l. The
unfactored join F_unf comes from hp's residual parts (--resid, e.g. #1124's base8_ks100600.npz) or from a second
coefficient file at the state's own a and ks (--coef2, profile_s.py --coef). Their difference is
Y_ks(x_l) - A_0(x_l): the content of the bands E^j A_j, j >= 1, at the last node, plus each series' own error.

Pass criteria, fixed before the runs:
  - step 4: max |F_fact| <= 2 max |F_unf| ("as small as the unfactored one");
  - the difference max |F_fact - F_unf| is reported against --bar (1e-64): at or below it "E content below bar",
    otherwise WATCH with the number;
  - --mutate=block takes the last segment's join rows (block K - 1) for F_unf, and --mutate=xl flips x_l's sign in
    the factored series' p and m: each must make the step 4 criterion FAIL on a state whose residual is below the
    moved terms;
  - --planted: geometric series y_k = r^k on every theta point with known sums and a planted node equal to them; max
    |F_fact| must be at most 1e-60 at K = 230 (r t_l = 0.5, truncation 2.4e-69), and --mutate=xl must exceed it.

    python3 join_s.py --planted [--mutate=xl]
    python3 join_s.py STATE.npz --coef COEF.npz (--resid PARTS.npz | --coef2 COEF2.npz) [--bar B] [--dps P]
        [--mutate=block|xl] [--out OUT.json]

Exit status 1 when a check fails.
"""
import json
import sys

import mpmath as mp
import numpy as np

from profile_s import opts


def load_z(path):
    d = np.load(path, allow_pickle=True)
    mt = json.loads(str(d["meta"]))
    parts = [d[k] for k in ("zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7") if k in d.files]
    return mt, [mp.fsum(mp.mpf(float(p[i])) for p in parts) for i in range(len(parts[0]))]


def series_at(coef, tl, xl):
    """(p, m, c) at x_l from a coefficient file's U, V, c summed at t_l"""
    out = {}
    for nm in ("U", "V", "c"):
        ys = coef[nm]
        tp = mp.mpf(1)
        acc = [mp.mpf(0)] * ys.shape[1]
        for k in range(ys.shape[0]):
            acc = [acc[i] + mp.mpf(ys[k][i]) * tp for i in range(len(acc))]
            tp *= tl
        out[nm] = acc
    p = [(u + xl * v) / 2 for u, v in zip(out["U"], out["V"])]
    m = [(u - xl * v) / 2 for u, v in zip(out["U"], out["V"])]
    return p, m, out["c"]


def mx(v):
    return max(abs(x) for x in v)


def lg(x):
    return float(mp.log10(x)) if x > 0 else -999.0


def planted(mutate):
    mp.mp.dps = 90
    M, xl, a = 4, mp.mpf("0.7"), mp.mpf(1)
    zl = xl * xl
    tl = (1 - zl) / (1 + a * zl)
    K = 230
    r = {"U": mp.mpf("0.5") / tl, "V": mp.mpf("0.3") / tl, "c": mp.mpf("0.2") / tl}
    coef = {nm: np.array([[mp.nstr(r[nm] ** k * (i + 1), 90) for i in range(M)] for k in range(K + 1)])
            for nm in r}
    s = {nm: [(i + 1) / (1 - r[nm] * tl) for i in range(M)] for nm in r}
    node = [(u + xl * v) / 2 for u, v in zip(s["U"], s["V"])] + [(u - xl * v) / 2 for u, v in zip(s["U"], s["V"])] \
        + s["c"]
    p, m, c = series_at(coef, tl, -xl if mutate else xl)
    F = [x - y for x, y in zip(p + m + c, node)]
    good = mx(F) <= mp.mpf("1e-60")
    print("planted K %d: max |F_fact| 1e%.1f (bar 1e-60) %s" % (K, lg(mx(F)), "PASS" if good else "FAIL"))
    return good


def main():
    o, pos = opts(sys.argv[1:])
    mut = o.get("mutate", "")
    if "planted" in o:
        sys.exit(0 if planted(mut == "xl") else 1)
    mp.mp.dps = int(o.get("dps", "90"))
    bar = mp.mpf(o.get("bar", "1e-64"))
    mt, z = load_z(pos[0])
    M, K = int(mt["M"]), len(mt["nodes"])
    xl = mp.mpf(float(mt["nodes"][-1]))
    xs = -xl if mut == "xl" else xl
    zl = xl * xl
    on = 2 * M + 3 * M * (K - 1)
    node = z[on:on + 3 * M]

    def join(path, x):
        c = np.load(path, allow_pickle=True)
        a = mp.mpf(float(c["a"]))
        tl = (1 - zl) / (1 + a * zl)
        p, m, cc = series_at(c, tl, x)
        return [x - y for x, y in zip(p + m + cc, node)], float(c["a"]), int(c["ks"])

    Ff, af, kf = join(o["coef"], xs)
    if "resid" in o:
        d = np.load(o["resid"])
        parts = [d["arr_%d" % q] for q in range(len(d.files))]
        b = K - 1 if mut == "block" else K
        Fu = [mp.fsum(mp.mpf(float(p[i])) for p in parts) for i in range(3 * M * b, 3 * M * (b + 1))]
        src = "hp residual %s, block %d" % (o["resid"], b)
    else:
        Fu, au, ku = join(o["coef2"], xl)
        src = "series %s, a %g, ks %d" % (o["coef2"], au, ku)
    diff = [x - y for x, y in zip(Ff, Fu)]
    res = {}
    print("state %s D %g M %d: factored series a %g, K %d; unfactored from %s" % (pos[0], mt["D"], M, af, kf, src))
    for q, nm in enumerate(("p", "m", "c")):
        sl = slice(q * M, (q + 1) * M)
        res[nm] = dict(fact=lg(mx(Ff[sl])), unf=lg(mx(Fu[sl])), diff=lg(mx(diff[sl])))
        print("  %s  |F_fact| 1e%7.2f  |F_unf| 1e%7.2f  |F_fact - F_unf| 1e%7.2f" % (nm, res[nm]["fact"],
                                                                               res[nm]["unf"], res[nm]["diff"]))
    small = mx(Ff) <= 2 * mx(Fu)
    below = mx(diff) <= bar
    print("step 4 (|F_fact| <= 2 |F_unf|): %s; E content at x_l 1e%.2f against bar 1e%.0f: %s" % (
        "PASS" if small else "FAIL", lg(mx(diff)), lg(bar), "below bar" if below else "WATCH"))
    if "out" in o:
        with open(o["out"], "w") as f:
            json.dump(dict(state=pos[0], D=mt["D"], M=M, coef=o["coef"], a_fact=af, K_fact=kf, unf=src,
                           fields=res, fact=lg(mx(Ff)), unf_max=lg(mx(Fu)), diff=lg(mx(diff)), bar=float(bar),
                           step4="PASS" if small else "FAIL", mutate=mut), f)
    sys.exit(0 if small else 1)


if __name__ == "__main__":
    main()
