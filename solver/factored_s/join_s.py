"""Step 4 of #1126: form S's horizon join with the slow band A_0 alone against the unfactored series.

The horizon block's rows of form S's residual are (multishoot 4.1.0 residual.rs block_rows, hp form_s.rs right_state)

    F_h = (p, m, c)_series(x_l) - (p, m, c)_z(last node),    p = (U + x_l V)/2,  m = (U - x_l V)/2,

with no row scale, at rows 3 M K .. 3 M (K + 1) of a K-node state and the last node's fields at 2 M + 3 M (K - 1).
The factored join F_fact sums the series of COEF (band0_s.py --coef: A_0's orders, any Moebius a) at t_l. The
unfactored join F_unf comes from hp's residual parts (--resid, e.g. #1124's base8_ks100600.npz) or from a second
coefficient file at the state's own a and ks (--coef2, profile_s.py --coef), or only its recorded max |F| (--fref, from
the run that converged the state; no per-row difference then). Their difference is
Y_ks(x_l) - A_0(x_l): the content of the bands E^j A_j, j >= 1, at the last node, plus each series' own error.

hp's frozen horizon block (model.rs Ctx::freeze) imposes the p join only on the odd theta harmonics k <= kfreeze; its
p rows at k > kfreeze are p1's own harmonics (P_high p1), held at h by form_s.py's HeldS (patch_held2.py's 5:13) or
pinned to zero above them. --held LO:HI projects the harmonics LO..HI (odd; for kfreeze 3 at M 32, 5:31) out of both
sides' p rows before the comparison and reports the factored join's part there on its own. With --fref there are no
rows to project. On theta_i = i pi/M the odd harmonics |k| <= M - 1 are a basis of the M samples. --held_m 1 projects
the same harmonics out of the m rows too: a state whose frozen block holds p1's harmonics at values off the regular
horizon's (I1088's D 10^4 state holds 5-13 at the guess's values and pins those above to zero) carries that offset into
the m join, which the regular series does not reproduce.

Pass criteria, fixed before the runs:
  - step 4: max |F_fact| <= 2 max |F_unf| ("as small as the unfactored one");
  - the difference max |F_fact - F_unf| is reported against --bar (1e-64): at or below it "E content below bar",
    otherwise WATCH with the number;
  - --mutate=block takes the last segment's join rows (block K - 1) for F_unf, and --mutate=xl flips x_l's sign in
    the factored series' p and m: each must make the step 4 criterion FAIL on a state whose residual is below the
    moved terms;
  - --planted: geometric series y_k = r^k on every theta point with known sums and a planted node equal to them; max
    |F_fact| must be at most 1e-60 at K = 230 (r t_l = 0.5, truncation 2.4e-69), and --mutate=xl must exceed it.
    It also projects harmonics 5:13 out of a planted sum of odd harmonics 1..31 (M = 32): the rest must match to
    1e-80, and --mutate=held (the periodic, even-k basis) must fail.

    python3 join_s.py --planted [--mutate=xl|held]
    python3 join_s.py STATE.npz --coef COEF.npz (--resid PARTS.npz | --coef2 COEF2.npz | --fref F) [--held LO:HI
        [--held_m 1]] [--kmax K] [--bar B] [--dps P] [--mutate=block|xl] [--out OUT.json]

--kmax K sums COEF's orders below K only (K = N: A_0 alone from a file that also holds orders >= N).

The converged states solve hp's equations, whose omega carries 2 pi in double-double (multidouble's DD::TWO_PI, 9.5e-34
relative) in every lane, and whose quad- and octo-double lanes apply d/dtheta matrices good to about 2^-159
(hp/form_s.py dmat_corr). So COEF compared with a state's rows is formed with band0_s.py --two_pi dd --dmat hp. The
same series with exact 2 pi or exact matrices is the control: each must miss by its constant's error times the join's
gain in it.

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


def series_at(coef, tl, xl, kmax=None):
    """(p, m, c) at x_l from a coefficient file's U, V, c summed at t_l over the orders below kmax"""
    out = {}
    for nm in ("U", "V", "c"):
        ys = coef[nm][:kmax]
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


def split_held(v, held, odd=True):
    """(v without the theta harmonics +-k, k in held; that part) for samples v at theta_i = i pi/M"""
    M = len(v)
    th = [i * mp.pi / M for i in range(M)]
    part = [mp.mpf(0)] * M
    for k in held:
        kk = k if odd else k - 1
        ck = mp.fsum(v[i] * mp.expj(-kk * th[i]) for i in range(M)) / M
        part = [part[i] + 2 * mp.re(ck * mp.expj(kk * th[i])) for i in range(M)]
    return [v[i] - part[i] for i in range(M)], part


def planted_held(mutate):
    M = 32
    th = [i * mp.pi / M for i in range(M)]
    amp = {k: mp.mpf(1) / (k * k) * mp.expj(mp.mpf(k) / 7) for k in range(1, M, 2)}
    v = [mp.fsum(2 * mp.re(amp[k] * mp.expj(k * th[i])) for k in amp) for i in range(M)]
    keep = [mp.fsum(2 * mp.re(amp[k] * mp.expj(k * th[i])) for k in amp if not 5 <= k <= 13) for i in range(M)]
    rest, _ = split_held(v, range(5, 14, 2), odd=not mutate)
    err = mx([x - y for x, y in zip(rest, keep)])
    good = err <= mp.mpf("1e-80")
    print("planted held 5:13 of odd 1..31, M %d: rest off by 1e%.1f (bar 1e-80) %s" % (M, lg(err),
                                                                                     "PASS" if good else "FAIL"))
    return good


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
        g1, g2 = planted(mut == "xl"), planted_held(mut == "held")
        sys.exit(0 if g1 and g2 else 1)
    mp.mp.dps = int(o.get("dps", "90"))
    bar = mp.mpf(o.get("bar", "1e-64"))
    mt, z = load_z(pos[0])
    M, K = int(mt["M"]), len(mt["nodes"])
    xl = mp.mpf(float(mt["nodes"][-1]))
    xs = -xl if mut == "xl" else xl
    zl = xl * xl
    on = 2 * M + 3 * M * (K - 1)
    node = z[on:on + 3 * M]

    def join(path, x, kmax=None):
        c = np.load(path, allow_pickle=True)
        a = mp.mpf(float(c["a"]))
        tl = (1 - zl) / (1 + a * zl)
        p, m, cc = series_at(c, tl, x, kmax)
        tp = str(c["two_pi"]) if "two_pi" in c.files else "exact"
        tp += ", d/dtheta " + (str(c["dmat"]) if "dmat" in c.files else "exact")
        return [x - y for x, y in zip(p + m + cc, node)], float(c["a"]), min(int(c["ks"]), (kmax or 10 ** 9) - 1), tp

    Ff, af, kf, tpf = join(o["coef"], xs, int(o["kmax"]) if "kmax" in o else None)
    if "resid" in o:
        d = np.load(o["resid"])
        parts = [d["arr_%d" % q] for q in range(len(d.files))]
        b = K - 1 if mut == "block" else K
        Fu = [mp.fsum(mp.mpf(float(p[i])) for p in parts) for i in range(3 * M * b, 3 * M * (b + 1))]
        src = "hp residual %s, block %d" % (o["resid"], b)
    elif "coef2" in o:
        Fu, au, ku, tpu = join(o["coef2"], xl)
        src = "series %s, a %g, ks %d, 2 pi %s" % (o["coef2"], au, ku, tpu)
    else:
        Fu = [mp.mpf(o["fref"])] + [mp.mpf(0)] * (3 * M - 1)
        src = "the state's recorded max |F| %s (no rows)" % o["fref"]
    held, hpart, mpart = [], None, None
    if "held" in o:
        lo, hi = (int(q) for q in o["held"].split(":"))
        held = list(range(lo, hi + 1, 2))
        Ff[:M], hpart = split_held(Ff[:M], held)
        if "fref" not in o:
            Fu[:M], _ = split_held(Fu[:M], held)
        src += "; p harmonics %d:%d projected out" % (lo, hi)
        if o.get("held_m") == "1":
            Ff[M:2 * M], mpart = split_held(Ff[M:2 * M], held)
            if "fref" not in o:
                Fu[M:2 * M], _ = split_held(Fu[M:2 * M], held)
            src += ", and from m"
    diff = [x - y for x, y in zip(Ff, Fu)]
    res = {}
    print("state %s D %g M %d: factored series a %g, K %d, 2 pi %s; unfactored from %s" % (pos[0], mt["D"], M, af, kf,
                                                                                         tpf, src))
    for q, nm in enumerate(("p", "m", "c")):
        sl = slice(q * M, (q + 1) * M)
        res[nm] = dict(fact=lg(mx(Ff[sl])), unf=lg(mx(Fu[sl])), diff=lg(mx(diff[sl])))
        print("  %s  |F_fact| 1e%7.2f  |F_unf| 1e%7.2f  |F_fact - F_unf| 1e%7.2f" % (nm, res[nm]["fact"],
                                                                               res[nm]["unf"], res[nm]["diff"]))
    if held:
        print("  factored join's p in the held harmonics (not imposed by the held state): 1e%.2f" % lg(mx(hpart)))
    if mpart is not None:
        print("  factored join's m in the held harmonics: 1e%.2f" % lg(mx(mpart)))
    small = mx(Ff) <= 2 * mx(Fu)
    below = mx(diff) <= bar
    print("step 4 (|F_fact| <= 2 |F_unf|): %s; E content at x_l 1e%.2f against bar 1e%.0f: %s" % (
        "PASS" if small else "FAIL", lg(mx(diff)), lg(bar), "below bar" if below else "WATCH"))
    if "out" in o:
        with open(o["out"], "w") as f:
            json.dump(dict(state=pos[0], D=mt["D"], M=M, coef=o["coef"], a_fact=af, K_fact=kf, two_pi=tpf, unf=src,
                           fields=res, fact=lg(mx(Ff)), unf_max=lg(mx(Fu)), diff=lg(mx(diff)), bar=float(bar),
                           step4="PASS" if small else "FAIL", mutate=mut, held=held,
                           held_part=lg(mx(hpart)) if held else None,
                           held_m_part=lg(mx(mpart)) if mpart is not None else None), f)
    sys.exit(0 if small else 1)


if __name__ == "__main__":
    main()
