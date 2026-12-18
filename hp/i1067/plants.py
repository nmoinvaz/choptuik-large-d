#!/usr/bin/env python3
"""Planted families for the ratio fit of Delta's Taylor series in D at D0 3.0475, and the M 512 and M 384 series read against them
(#1067; the plan in notes/DIRECTION_REVIEW.md 2.6, fixed before the fit).

The fit is series_singularity.fit (the ratio method with Domb and Sykes' 1/k extrapolation) on the windows 3..6, 3..7, 3..8 and
4..8. Each plant is a Taylor series at D0 3.0475 of 12 orders, made at 40 digits by mpmath and rounded to float64, as
series_singularity.coeffs reads a stored series (delta_hi + delta_lo in float64).

    cd hp && python3 i1067/plants.py                        the plants and their checks, no real data
    cd hp && python3 i1067/plants.py --mutate               the control: the pole planted at 3.003, the checks expecting 3.000
    cd hp && python3 i1067/plants.py M512.npz M384.npz      also the two series against the plants, and the plan's verdict

M512.npz and M384.npz are raw I1067-dh610/series_D3.0475_M512_N12.npz and I1067-dh610/ref/series_D3.0475_M384p_N12.npz at
3777dd75 of choptuik-large-d-raw (`git show 3777dd75:<path> > file`).

Families, f = 1.6 + 0.9 (D - D*)^mu (1 + c (D - D*)^theta) + 0.3 (D - D*) plus the extra terms:
    S3  D* = 3: mu 0.15, 0.3, 0.5, 0.55, 0.7, 1.5 at c 0.8; c -2, -0.8, 2 at mu 0.55; the pole (mu -1, c 0.8); the pole with
        a half-power term (mu -1, c 0.8, theta 1/2)
    G   D* 2.985, 2.990, 2.995 with mu 0.5 and 0.55 (c 0.8)
    T   S3's mu 0.55 plant plus a branch point of exponent 0.5 and amplitude 0.3, at D 3.1075 (0.3 (3.1075 - D)^0.5) or as the
        pair 3.0431 +- 0.06i (0.3 (D - z)^0.5 plus its conjugate)
Checks: C1 the pole at c 0.8 reads D* = 3 to 1e-9 on every window (its ratios are constant from order 2); C2 P2 of
series_singularity.py (mu 0.7, window 3..6) reads within 0.01 of 3; C3 this script's plant equals planted_series bit for bit on
the S3 and G plants of theta 1 and no extra term; C4 la.lstsq (double-double) gives the float64 fit's D* to 1e-9 on every
plant and window.
Verdict (real data): S3's range on a window, widened by the M sensitivity |D*(M 512) - D*(M 384)|, against M 512's D*; a T plant
counts on a window only if its line's rms is at most 10 times M 512's there. O1 inside on every window; O2 below on 3..8 and 4..8;
O3 below on some windows only; O4 above on some window.
Exit 0 when every check passes; with --mutate, 0 when C1 fails as it must and 1 when it passes.

    cd hp && python3 i1067/plants.py M512.npz M384.npz --scan       also the scan below (about a minute)

--scan (added after the verdict, so not part of the plan): the S3 form, one singularity with theta 1, on a grid of D* 2.984..3.004
(step 0.002), mu 0.05..2.95 (step 0.1) and c -4..4 (step 0.25), then a grid of steps 0.01 and 0.025 around the best point. For
each D* it prints the (mu, c) whose four window readings lie closest to M 512's (the largest difference over the windows) and that
plant's mu readings. The regular part and the amplitude change only orders 0 and 1, which no window reads.

The verdict also prints the ratios r_k of orders 3..8 and the quotients q_k = (r_k - r_{k-1}) / (r_{k-1} - r_{k-2}), which the fit's
line r_k = a + b/k fixes at (k - 2)/k.
"""
import os
import sys

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path[:0] = [HP, os.path.join(HP, "..", "solver", "proof")]
import series_singularity as SS  # noqa: E402
import la  # noqa: E402     double-double least squares (multidouble, requirements-dd.txt)

D0 = 3.0475
WINDOWS = ((3, 6), (3, 7), (3, 8), (4, 8))
TOL_POLE = 1e-9
TOL_LA = 1e-9
RMS_FACTOR = 10.0


def plant(Ds, mu, c=0.8, theta=1, extra=(), N=12):
    """Taylor coefficients at D0 of 1.6 + 0.9 (D - Ds)^mu (1 + c (D - Ds)^theta) + 0.3 (D - Ds) plus each extra (amp, z, nu):
    amp (z - D)^nu for a real z above D0, amp (D - z)^nu plus its conjugate for a complex z"""
    mp.mp.dps = 40

    def f(D):
        v = 1.6 + 0.9 * (D - Ds) ** mu * (1 + c * (D - Ds) ** theta) + 0.3 * (D - Ds)
        for amp, z, nu in extra:
            if isinstance(z, complex):
                v += 2 * mp.re(amp * (D - mp.mpc(z)) ** nu)
            else:
                v += amp * (z - D) ** nu
        return v
    return np.array([float(x) for x in mp.taylor(f, mp.mpf(D0), N)])


def families(pole_at=3.0):
    """(family, label, true D*, kwargs of plant, uses planted_series' form) in the plan's order"""
    out = []
    for mu in (0.15, 0.3, 0.5, 0.55, 0.7, 1.5):
        out.append(("S3", f"mu {mu}, c 0.8", 3.0, dict(Ds=3.0, mu=mu), True))
    for c in (-2.0, -0.8, 2.0):
        out.append(("S3", f"mu 0.55, c {c}", 3.0, dict(Ds=3.0, mu=0.55, c=c), False))
    out.append(("S3", "pole, c 0.8", 3.0, dict(Ds=pole_at, mu=-1), pole_at == 3.0))
    out.append(("S3", "pole, half-power term", 3.0, dict(Ds=3.0, mu=-1, theta=mp.mpf(1) / 2), False))
    for Ds in (2.985, 2.990, 2.995):
        for mu in (0.5, 0.55):
            out.append(("G", f"D* {Ds}, mu {mu}", Ds, dict(Ds=Ds, mu=mu), True))
    out.append(("T", "mu 0.55 + 0.3 at 3.1075", 3.0, dict(Ds=3.0, mu=0.55, extra=((0.3, 3.1075, 0.5),)), False))
    out.append(("T", "mu 0.55 + 0.3 pair 3.0431+-0.06i", 3.0, dict(Ds=3.0, mu=0.55, extra=((0.3, complex(3.0431, 0.06), 0.5),)), False))
    return out


def la_hstar(dk, k1, k2):
    ks = np.arange(k1, k2 + 1)
    r = dk[ks] / dk[ks - 1]
    a, b = la.lstsq(np.c_[np.ones_like(ks, dtype=float), 1.0 / ks], r, cov=False).x
    return 1.0 / a


def read(dk):
    """{window: (D*, mu, rms, D* by la.lstsq)}"""
    out = {}
    for k1, k2 in WINDOWS:
        h, m, res = SS.fit(dk, k1, k2)
        out[(k1, k2)] = (D0 + h, m, res, D0 + la_hstar(dk, k1, k2))
    return out


def wname(w):
    return f"{w[0]}..{w[1]}"


def main(argv):
    mutate = "--mutate" in argv
    files = [a for a in argv if not a.startswith("--")]
    if len(files) not in (0, 2):
        raise SystemExit(__doc__)
    rows = []
    checks = {}
    c3 = True
    c4 = 0.0
    for fam, label, true, kw, ps_form in families(pole_at=3.003 if mutate else 3.0):
        dk = plant(**kw)
        if ps_form:
            c3 = c3 and np.array_equal(dk, SS.planted_series(kw["Ds"], kw["mu"], D0))
        rd = read(dk)
        c4 = max(c4, max(abs(v[0] - v[3]) for v in rd.values()))
        rows.append((fam, label, true, rd))
    print(f"plants at D0 {D0}, 12 orders, windows " + ", ".join(wname(w) for w in WINDOWS) + "; D* read, bias = D* - true, mu read, rms")
    for fam, label, true, rd in rows:
        cells = "  ".join(f"{wname(w)}: {v[0]:.4f} ({v[0] - true:+.4f}) mu {v[1]:.3f} rms {v[2]:.1e}" for w, v in rd.items())
        print(f"  {fam} {label:34s} true {true:.3f}  {cells}")
    pole = next(rd for fam, label, true, rd in rows if label == "pole, c 0.8")
    checks["C1"] = all(abs(v[0] - 3.0) <= TOL_POLE for v in pole.values())
    p2 = SS.fit(SS.planted_series(3.0, 0.7, D0), 3, 6)
    checks["C2"] = abs(D0 + p2[0] - 3.0) <= 0.01
    checks["C3"] = c3
    checks["C4"] = c4 <= TOL_LA
    print(f"C1 pole at c 0.8 reads 3 to {TOL_POLE:g} on every window: max |D* - 3| "
          f"{max(abs(v[0] - 3.0) for v in pole.values()):.2e}{' (mutated: planted at 3.003)' if mutate else ''}: "
          f"{'PASS' if checks['C1'] else 'FAIL'}")
    print(f"C2 P2 (mu 0.7, 3..6) within 0.01 of 3: D* {D0 + p2[0]:.4f}: {'PASS' if checks['C2'] else 'FAIL'}")
    print(f"C3 plant equals planted_series bit for bit: {'PASS' if checks['C3'] else 'FAIL'}")
    print(f"C4 la.lstsq D* equals the float64 fit's to {TOL_LA:g}: max difference {c4:.2e}: {'PASS' if checks['C4'] else 'FAIL'}")
    if files:
        verdict(files, rows)
        if "--scan" in argv:
            scan(files[0])
    if mutate:
        return 0 if not checks["C1"] else 1
    return 0 if all(checks.values()) else 1


def verdict(files, rows):
    real = {}
    for name, path in zip(("M512", "M384"), files):
        D0r, dk = SS.coeffs(path)
        if D0r != D0:
            raise SystemExit(f"{path}: D0 {D0r}, not {D0}")
        real[name] = read(dk)
    for name, path in zip(("M512", "M384"), files):
        dk = SS.coeffs(path)[1]
        r = dk[1:9] / dk[0:8]                            # r[k - 1] = r_k, k = 1..8
        q = [(r[k - 1] - r[k - 2]) / (r[k - 2] - r[k - 3]) for k in range(5, 9)]
        print(f"{name} ratios r_3..r_8: " + " ".join(f"{x:.4f}" for x in r[2:8]) + "; q_5..q_8: " + " ".join(f"{x:.3f}" for x in q)
              + " (a + b/k: " + " ".join(f"{(k - 2) / k:.3f}" for k in range(5, 9)) + ")")
    s3 = [rd for fam, label, true, rd in rows if fam == "S3"]
    below, above = [], []
    print("real series against S3 (D* = 3), per window")
    for w in WINDOWS:
        r512, r384 = real["M512"][w], real["M384"][w]
        sens = abs(r512[0] - r384[0])
        lo, hi = min(rd[w][0] for rd in s3), max(rd[w][0] for rd in s3)
        state = "below" if r512[0] < lo - sens else "above" if r512[0] > hi + sens else "inside"
        (below if state == "below" else above if state == "above" else []).append(w)
        print(f"  {wname(w)}: M 512 D* {r512[0]:.4f} mu {r512[1]:.3f} rms {r512[2]:.1e}; M 384 D* {r384[0]:.4f}; M sensitivity {sens:.1e}; "
              f"S3 range {lo:.4f}..{hi:.4f} (bias {lo - 3:+.4f}..{hi - 3:+.4f}); M 512 {r512[0] - 3:+.4f} from 3, {state}"
              + (f", {lo - sens - r512[0]:.4f} below the widened range" if state == "below" else ""))
        for fam, label, true, rd in rows:
            if fam == "T":
                counted = rd[w][2] <= RMS_FACTOR * r512[2]
                print(f"      T {label}: D* {rd[w][0]:.4f} rms {rd[w][2]:.1e}, {'counted' if counted else 'not counted'}"
                      + (", reads at or below M 512" if counted and rd[w][0] <= r512[0] else ""))
    d_real = real["M512"][(4, 8)][0] - real["M512"][(3, 6)][0]
    d_s3 = [rd[(4, 8)][0] - rd[(3, 6)][0] for rd in s3]
    print(f"drift 3..6 to 4..8: M 512 {d_real:+.4f}; S3 plants {min(d_s3):+.4f}..{max(d_s3):+.4f}"
          + ("; opposite in sign to every S3 plant's" if all(np.sign(d) != np.sign(d_real) for d in d_s3) else ""))
    print("G (D* below 3): largest |D* read - M 512's| over the windows")
    for fam, label, true, rd in rows:
        if fam == "G":
            print(f"  {label}: {max(abs(rd[w][0] - real['M512'][w][0]) for w in WINDOWS):.4f} "
                  f"(reads " + ", ".join(f"{rd[w][0]:.4f}" for w in WINDOWS) + f"; drift {rd[(4, 8)][0] - rd[(3, 6)][0]:+.4f})")
    t_low = any(rd[w][2] <= RMS_FACTOR * real["M512"][w][2] and rd[w][0] <= real["M512"][w][0]
                for fam, label, true, rd in rows if fam == "T" for w in ((3, 8), (4, 8)))
    if above:
        out = "O4: above S3's range on " + ", ".join(wname(w) for w in above)
    elif (3, 8) in below and (4, 8) in below:
        out = "O2: below S3's range on 3..8 and 4..8" + ("; a counted T plant at D = 3 reads as low, so no claim" if t_low else "")
    elif below:
        out = "O3: below S3's range on " + ", ".join(wname(w) for w in below) + " only"
    else:
        out = "O1: inside S3's range on every window"
    print("verdict: " + out)


def scan(path):
    _, dk = SS.coeffs(path)
    real = [SS.fit(dk, k1, k2) for k1, k2 in WINDOWS]
    print("scan (post hoc): per D*, the S3-form plant (theta 1) closest to M 512's four readings")
    print("  M 512 reads D* " + ", ".join(f"{D0 + h:.4f}" for h, m, r in real) + "; mu " + ", ".join(f"{m:.3f}" for h, m, r in real))
    def best_of(Ds, mus, cs, best=None):
        for mu in mus:
            for c in cs:
                if abs(mu - round(mu)) < 1e-9:          # an integer mu with theta 1 is a polynomial, no singularity
                    continue
                dk_p = plant(float(Ds), float(mu), c=float(c))
                got = [SS.fit(dk_p, k1, k2) for k1, k2 in WINDOWS]
                miss = max(abs(g[0] - r[0]) for g, r in zip(got, real))
                if best is None or miss < best[0]:
                    best = (miss, mu, c, got)
        return best

    for Ds in np.round(np.arange(2.984, 3.0041, 0.002), 3):
        best = best_of(Ds, np.round(np.arange(0.05, 2.96, 0.1), 2), np.round(np.arange(-4.0, 4.01, 0.25), 2))
        mu0, c0 = best[1], best[2]                       # then a finer grid around it: mu step 0.01, c step 0.025
        best = best_of(Ds, np.round(mu0 + np.arange(-0.1, 0.101, 0.01), 3), np.round(c0 + np.arange(-0.25, 0.251, 0.025), 3), best)
        miss, mu, c, got = best
        print(f"  D* {Ds:.3f}: closest mu {mu:.2f}, c {c:+.2f}: largest D* difference {miss:.1e}; reads D* "
              + ", ".join(f"{D0 + g[0]:.4f}" for g in got) + "; mu " + ", ".join(f"{g[1]:.3f}" for g in got))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
