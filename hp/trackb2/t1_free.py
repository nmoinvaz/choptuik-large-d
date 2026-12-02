"""T1 of hp/trackb2/PLAN.md (#1148): the free field through the path code (path.py), against t1_closed.py.

The path carries form S with c = B = 1 and omega d/dtheta -> lambda, with its lambda-tangent (path.FreeT), from the
centre to x0 = xi1 n^(1/2) above (f+) and below (f-) the cut; f = ((p - m)/x - (p + m))/lambda, and dJ/dlambda comes
from the tangent fields. Steps: Hermite-Obreshkov [40/42] (order 82), eta 0.1. The closed form is mpmath's hyp2f1 at
z0 +- i eps (t1_closed.py), which shares no code with the path. P = 160 digits (532 bits).

  part 1  16 runs, n 998 and 3998, lambda = i j omega (j = 1, 3, 5, 7; omega = 2 pi/1.645), xi1 0.2 and 0.3:
          |Im f+ - Im f+_closed| <= 1e-40 |Im f+_closed|.
  part 2  planted roots lambda* = -1, -2, -3 at both n and both xi1: Newton in complex lambda on the jump
          J = f+ - f- from lambda* + 0.05 - 0.04i, with dJ/dlambda from the tangent fields. Pass: |lambda -
          lambda*| <= 1e-60, and every step with r_k = |J|/|dJ/dlambda| <= 1e-3 has r_(k+1) <= max(100 r_k^2, 1e-140)
          (the residual at least squares, up to a constant 100 and the arithmetic's floor).
  part 3  kappa_J = |f+(x0)| / |dJ/dlambda| at the 16 runs of part 1 and the 12 of part 2 (at lambda*):
          kappa_J(3998)/kappa_J(998) in [1/3, 3] for each (lambda, xi1). t1_closed.py gives 0.84-1.21 before the run.
  map     sympy: with p + m = k1 x f_x and p - m = k2 x (lambda f + x f_x), both equations vanish modulo the
          hypergeometric equation when k1 = k2 = 1.

Controls (PLAN.md; each mutated run must exit non-zero):
  --mutate=inside  the rows are read at the real point x0' = 0.9: |dJ/dlambda| must fall below 1e-100 at every
                   planted root, and the script reports "no selection".
  --mutate=n       the path runs with n + 1 and the closed form with n: part 1 must fail by more than 1e-3.
  --mutate=map     the map check with k2 = 2 must give a nonzero remainder.

    python3 t1_free.py [--parts=1,2,3,map] [--mutate=...] [--out=DIR]

Exit status 0 when every part passes, 1 otherwise.
"""
import json
import sys
import time

import mpmath as mp
from flint import acb, arb, ctx

import path as PA
import t1_closed as TC

DIGITS = 160
BITS = 532
PHI0 = None  # set in main: 5 pi/8, G0's decision


def to_mp(v):
    return mp.mpc(mp.mpf(v.real.mid().str(DIGITS + 20, radius=False)), mp.mpf(v.imag.mid().str(DIGITS + 20, radius=False)))


K_HO, ETA = 40, 0.1


def path_f(lam, n, x0, sign):
    """(f, df/dlambda) at x0 from the path on side sign, and the path's statistics"""
    m = PA.FreeT(lam, n)
    t = time.time()
    y, st, _ = PA.run(m, x0, PHI0, sign=sign, k=K_HO, eta=ETA)
    f, fl = m.readout(acb(x0), y)
    st["time_s"] = time.time() - t
    return f, fl, st


def jump(lam, n, x0):
    """f+, J = f+ - f-, dJ/dlambda, the two paths' time, and the upper path's statistics"""
    fp, flp, s1 = path_f(lam, n, x0, +1)
    fm, flm, s2 = path_f(lam, n, x0, -1)
    return fp, fp - fm, flp - flm, s1["time_s"] + s2["time_s"], s1


def check_map(mutate):
    import sympy as sp
    x, lam, n = sp.symbols("x lambda n")
    k1, k2 = 1, (2 if mutate == "map" else 1)
    f = sp.Function("f")
    F, Fx, Fxx = f(x), sp.diff(f(x), x), sp.diff(f(x), x, 2)
    s, d = k1 * x * Fx, k2 * x * (lam * F + x * Fx)
    p, m = (s + d) / 2, (s - d) / 2
    E3 = x * (x - 1) * sp.diff(p, x) + lam * x * p + p - n / 2 * (p + m)
    E4 = x * (x + 1) * sp.diff(m, x) + lam * x * m - m + n / 2 * (p + m)
    a, b, c, z = lam / 2, (lam + 1) / 2, (n + 1) / 2, x ** 2
    hyp = z * (1 - z) * (Fxx - Fx / x) / (4 * x ** 2) + (c - (a + b + 1) * z) * Fx / (2 * x) - a * b * F
    fxx = sp.solve(hyp, Fxx)[0]
    rem = [sp.simplify(E.subs(Fxx, fxx)) for E in (E3, E4)]
    ok = all(r == 0 for r in rem)
    print("map: remainders %s -> %s" % (rem, "PASS" if ok else "FAIL"))
    return ok


def main():
    global PHI0
    o = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
    parts = o.get("parts", "1,2,3,map").split(",")
    mut = o.get("mutate", "")
    outdir = o.get("out")
    ctx.prec = BITS
    mp.mp.dps = DIGITS + 40
    PHI0 = 5 * arb.pi() / 8
    eps = mp.mpf(10) ** (-(DIGITS + 20))
    om = 2 * arb.pi() / arb("1.645")
    om_mp = 2 * mp.pi / mp.mpf("1.645")
    rows, csv = [], []
    ok = True
    kap = {}
    xis = ("0.2", "0.3")
    ns = (998, 3998)
    t_all = time.time()
    if "map" in parts:
        ok &= check_map(mut)
    if "1" in parts or "3" in parts:
        for xi in xis:
            for n in ns:
                for j in (1, 3, 5, 7):
                    n_path = n + 1 if mut == "n" else n
                    z0 = n * mp.mpf(xi) ** 2
                    x0 = arb(mp.nstr(mp.sqrt(z0), DIGITS + 20))
                    lam = acb(0, j * om)
                    lam_mp = mp.mpc(0, j * om_mp)
                    fp, J0, dJ, tt, st = jump(lam, n_path, x0)
                    fpc = TC.f_pm(lam_mp, n, z0, +1, eps)
                    d1 = abs(mp.im(to_mp(fp)) - mp.im(fpc)) / abs(mp.im(fpc))
                    r = dict(part=1, n=n, xi1=xi, j=j, im_f=mp.nstr(mp.im(to_mp(fp)), 30),
                             im_f_closed=mp.nstr(mp.im(fpc), 30), rel_diff=float(d1), steps=st["steps"],
                             newton=st["newton"], series=st["series"], K0=st["K0"], time_s=round(st["time_s"], 2),
                             time_two_paths_s=round(tt, 2), floor=st.get("floor"))
                    if "3" in parts:
                        r["kappa_J"] = float(abs(to_mp(fp)) / abs(to_mp(dJ)))
                        kap[(xi, "j%d" % j, n)] = r["kappa_J"]
                    if "1" in parts:
                        ok &= d1 <= mp.mpf("1e-40")
                    print(json.dumps(r))
                    rows.append(r)
                    csv.append([n + 2, 1, DIGITS, r.get("kappa_J", ""), r.get("kappa_J", ""), r["time_s"], "", "", "%.3e"
                                % d1, "T1 part 1 j=%d xi1=%s" % (j, xi)])
                    sys.stdout.flush()
    if "2" in parts or "3" in parts or mut == "inside":
        for xi in xis:
            for n in ns:
                z0 = n * mp.mpf(xi) ** 2
                x0 = arb("0.9") if mut == "inside" else arb(mp.nstr(mp.sqrt(z0), DIGITS + 20))
                for k in (1, 2, 3):
                    lam_s = acb(-k)
                    lam = lam_s + acb(arb("0.05"), arb("-0.04"))
                    hist, okq = [], True
                    t0 = time.time()
                    for it in range(12):
                        fp, J0, dJ, _, st = jump(lam, n, x0)
                        rk = float(abs(to_mp(J0)) / abs(to_mp(dJ))) if abs(to_mp(dJ)) > 0 else float("inf")
                        err = float(abs(to_mp(lam - lam_s)))
                        hist.append(dict(err=err, r=rk, dJ=float(abs(to_mp(dJ)))))
                        if mut == "inside":
                            break
                        if err <= 1e-60 or (len(hist) > 1 and hist[-2]["r"] < 1e-140):
                            break
                        lam = PA.mid(lam - J0 / dJ)
                    if mut == "inside":
                        sel = hist[0]["dJ"] >= 1e-100
                        print("inside: n %d xi1 %s lambda* %d: |dJ/dlambda| %.3e -> %s" % (
                            n, xi, -k, hist[0]["dJ"], "selection" if sel else "no selection"))
                        ok &= sel
                        continue
                    for a, b in zip(hist, hist[1:]):
                        if a["r"] <= 1e-3 and b["r"] > max(100 * a["r"] ** 2, 1e-140):
                            okq = False
                    passed = hist[-1]["err"] <= 1e-60 and okq
                    if "2" in parts:
                        ok &= passed
                    kJ = float(abs(to_mp(fp)) / hist[-1]["dJ"])
                    kap[(xi, "r%d" % k, n)] = kJ
                    r = dict(part=2, n=n, xi1=xi, lam_star=-k, iters=len(hist) - 1, err=[h["err"] for h in hist],
                             r=[h["r"] for h in hist], kappa_J=kJ, pass_=passed, time_s=round(time.time() - t0, 1))
                    print(json.dumps(r))
                    rows.append(r)
                    csv.append([n + 2, 1, DIGITS, kJ, kJ, r["time_s"], "", "", "%.3e" % hist[-1]["err"],
                                "T1 part 2 lambda*=%d xi1=%s" % (-k, xi)])
                    sys.stdout.flush()
    if "3" in parts and mut != "inside":
        for xi in xis:
            for tag in ("j1", "j3", "j5", "j7", "r1", "r2", "r3"):
                if (xi, tag, 998) in kap and (xi, tag, 3998) in kap:
                    q = kap[(xi, tag, 3998)] / kap[(xi, tag, 998)]
                    good = 1 / 3 <= q <= 3
                    ok &= good
                    print("part 3: xi1 %s %s kappa_J(3998)/kappa_J(998) = %.4f -> %s" % (xi, tag, q,
                                                                                          "PASS" if good else "FAIL"))
    print("T1 %s%s: %.0f s, %s" % ("parts " + ",".join(parts), (" mutate=" + mut) if mut else "",
                                   time.time() - t_all, "PASS" if ok else "FAIL"))
    if mut == "inside" and not ok:
        print("no selection")
    if outdir:
        tag = "t1" + ("_" + mut if mut else "")
        with open("%s/%s.json" % (outdir, tag), "w") as fh:
            json.dump(rows, fh, indent=1)
        if not mut:
            with open("%s/%s.csv" % (outdir, tag), "w") as fh:
                for c in csv:
                    fh.write(",".join(str(v) for v in c) + "\n")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
