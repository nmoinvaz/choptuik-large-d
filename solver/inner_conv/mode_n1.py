#!/usr/bin/env python3
"""mode_n1.py: how large n must be for the count of growing modes at D = infinity to hold at n (#361, proof/A_all_modes_n1.md).

K_e(lam) is the operator of mode_pilot.py's docstring. Its change from e = 1/n = 0 is bounded on the contour of mode_cert.py,
and the first-order shift of the physical mode is compared with the fit of hp/data/gamma_form_s_fit.csv.

    mode_n1.py form [--mutate=lam|weight|slope|metric]        sympy: K_e(lam) from the equations of A_all.md 1, against the docstring
    mode_n1.py first STATES_DIR [--mutate=factor|dropd|omega]  lam'(0) = -<l, dK/de h>/<l, dK/dlam h> at D = infinity against the CSV's a1
    mode_n1.py pilot STATES_DIR --csv=FILE                   float64 theta, inverse and phase along the contour at n = 2000, 1e4, 1e5 and infinity
    mode_n1.py bound CENTER.json RECORDS.jsonl... [--e1=..]  the perturbation bound from mode_cert.py's piece records; exit 1 when e1 is too large

Every number a command prints comes from a file it reads or writes. exit 1 when a check fails."""
import csv
import os
import sys

import numpy as np

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
mutate = kw.get("mutate")
HERE = os.path.dirname(os.path.abspath(__file__))
bad = 0


def check(name, ok):
    global bad
    bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] {name}", flush=True)


def form():
    """The linearization of the three evolution equations and of the gauge about (Y, Z, E, c), with the time derivative of
    e^(lam tau) h(xi, theta) equal to (lam + w d_theta) h, against the equations that define K_e(lam):
        (2T + 1 + lam + w d_theta) h = (1 + e (2T + 1)) (dc Z + c dZ),     u (2T + 2 + lam + w d_theta) dZ = 2T (c h + dc Y),
        (1 + e1 (2T + 2)) d = Y1 h + Z1 dZ + R1 d,                          2T dc = dc u E + c u d,   so dc = c I d
    with 2T = xi d_xi, u = xi^2, Y1 = (1 + e1 u E) Y, Z1 = e u (1 + e1 u E) Z, R1 = e1 u (P - 2E), P = (Y^2 + e u Z^2)/2."""
    import sympy as sp
    x, th, w, e, lam, eps = sp.symbols("xi theta omega e lambda epsilon")
    e1, u = e / (1 - e), x ** 2
    Y, Z, E, c, hY, hZ, hE, hc = (sp.Function(f)(x, th) for f in ("Y", "Z", "E", "c", "hY", "hZ", "hE", "hc"))
    dx = lambda f: x * sp.diff(f, x)
    # the evolution operator on a total field F + eps f: w d_theta (F + eps f) + eps lam f, since d_tau e^(lam tau) f = e^(lam tau)(lam + w d_theta) f
    # mutate=lam leaves lam out of the Z equation, as the review's control `half` does for B
    sh = lambda F, f, on=True: w * sp.diff(F, th) + eps * (w * sp.diff(f, th) + (lam if on else 0) * f)
    Yt, Zt, Et, ct = Y + eps * hY, Z + eps * hZ, E + eps * hE, c + eps * hc
    k = 2 if mutate == "weight" else 1
    S = ct * Zt; Q = (Yt ** 2 + e * u * Zt ** 2) / 2
    eq = [u * (dx(Yt) + Yt + sh(Y, hY) - S - e * (dx(S) + k * S)),
          x * (u * (dx(Zt) + 2 * Zt + sh(Z, hZ, mutate != "lam")) - dx(ct * Yt)),
          u * (Et + e1 * (dx(Et) + (3 if mutate == "slope" else 2) * Et) - Q - e1 * u * Et * (Q - Et)),
          dx(ct) - ct * u * Et * (2 if mutate == "metric" else 1)]
    lin = [sp.expand(sp.diff(q, eps).subs(eps, 0)) for q in eq]
    # the same four equations from the docstring's K_e: the residuals of its differential form
    d, dZ, h, dc = hE, hZ, hY, hc
    Y1, Z1, R1 = (1 + e1 * u * E) * Y, e * u * (1 + e1 * u * E) * Z, e1 * u * (Y ** 2 / 2 + e * u * Z ** 2 / 2 - 2 * E)
    S1 = dc * Z + c * dZ
    mode = [u * ((dx(h) + h + w * sp.diff(h, th) + lam * h) - (S1 + e * (dx(S1) + S1))),
            x * (u * (dx(dZ) + 2 * dZ + w * sp.diff(dZ, th) + lam * dZ) - dx(c * h + dc * Y)),
            u * ((d + e1 * (dx(d) + 2 * d)) - (Y1 * h + Z1 * dZ + R1 * d)),
            dx(dc) - dc * u * E - c * u * d]
    names = ("h (the first equation)", "dZ", "d (E)", "dc (gauge)")
    gauge = lambda f: sp.expand(f).subs(sp.Derivative(c, x), c * u * E / x).doit()
    for nm, a, b in zip(names, lin, mode):
        r = sp.simplify(gauge(sp.expand(a - b)))
        # c's equation 2T c = c u E replaces dx(c) wherever it appears in the base equations
        check(f"{nm}: linearization minus the docstring's form = {r if r != 0 else 0}", r == 0)
    # the multipliers on u^j e^(i mu theta): A of K, B and H
    j, mu = sp.symbols("j mu", integer=True)
    m = u ** j * sp.exp(sp.I * mu * th)
    A = (1 + e * (2 * j + 1)) / (2 * j + 1 + lam + sp.I * mu * w)
    Bm = 2 * (j + 1) / (2 * j + 2 + lam + sp.I * mu * w)
    src = u * m                                                                           # u^(j+1) e^(i mu theta), what B maps
    Bf = Bm * m
    r1 = sp.simplify(u * (dx(Bf) + 2 * Bf + w * sp.diff(Bf, th) + lam * Bf) - dx(src))
    check(f"B: u (2T + 2 + lam + w d_theta) B f - 2T f = {r1}", r1 == 0)
    f2 = A * m; r2 = sp.simplify((dx(f2) + f2 + w * sp.diff(f2, th) + lam * f2) - (m + e * (dx(m) + m)))
    check(f"A: (2T + 1 + lam + w d_theta) A m - (1 + e(2T + 1)) m = {r2}", r2 == 0)
    H = 1 / (1 + e1 * (2 * j + 2)); r3 = sp.simplify(H * m + e1 * (dx(H * m) + 2 * H * m) - m)
    check(f"H: (1 + e1 (2T + 2)) H m - m = {r3}", r3 == 0)
    return bad


STATES = lambda d, n: os.path.join(d, "inf17.npz" if n is None else f"st_17_46_{n + 2}.npz")


def modes_class():
    """mode_pilot.Modes with K_e(lam) rewritten so that a planted fault can enter: factor puts 1 + 2 e j in place of 1 + e (2 j + 1) in A, dropd leaves
    the feedback of E (Z1 and R1) out of d, omega takes the denominators' omega from the center series at e = 0 (the drift of omega left out)"""
    sys.path.insert(0, HERE)
    import mode_pilot as mp

    class KE(mp.Modes):
        def K(s, lam):
            e = s.e; w = s.w0 if mutate == "omega" and hasattr(s, "w0") else s.w
            if mutate == "dropd" and e: d = s.HY
            elif e: d = np.linalg.solve(np.eye(len(s.jv)) - s.HR - s.HZ @ s.B(lam, s.WI), s.HY + s.HZ @ s.B(lam, s.c_))
            else: d = s.HY
            dZ = s.B(lam, s.WI @ d + s.c_); a = (1 + e * (2 * s.jo + (0 if mutate == "factor" else 1))) / (2 * s.jo + 1 + lam + 1j * s.mo * w)
            return (a[:, None] * (s.GI @ d + s.co @ dZ))[s.inn]
    return mp, KE


def first():
    """lam'(0) of the physical mode at D = infinity: with F = 1 - K_e(lam), F h = 0 and l F = 0 at lam = 2, e = 0,
        d lam / d e = - <l, K1 h> / <l, K_lam h>,   K1 = d/de of K_e(lam) along the zeros (Y_e, w_e) of the solver, K_lam = d/dlam K_0(lam).
    K1 is (8 D(e) - 6 D(2e) + D(4e))/3 with D(e) = (K_e - K_0)/e from the states at n = 1e5 (and 5e4, 2.5e4), which removes the terms of order e and e^2.
    K_lam is the Cauchy sum of K_0 on a circle of radius 0.05 round 2 with 16 points, exact for the polynomial part up to order 15."""
    mp, KE = modes_class(); d = a_[1]; rho = float(kw.get("rho", 0.045)); J, M = (int(v) for v in kw.get("box", "36:17").split(":"))
    m0 = KE(STATES(d, None), J, M, rho); ns = (100000, 50000, 25000); ms = [KE(STATES(d, n), J, M, rho) for n in ns]
    for m in ms: m.w0 = m0.w
    m0.w0 = m0.w; lam0 = 2.0
    U, sv, Vh = np.linalg.svd(m0.F(lam0)); h = Vh[-1].conj(); lrow = U[:, -1].conj()
    print(f"  F(2) at e = 0: smallest singular values {sv[-1]:.1e}, {sv[-2]:.1e}", flush=True)
    N = 16; r = 0.05; phi = 2 * np.pi * np.arange(N) / N; ring = [lam0 + r * np.exp(1j * f) for f in phi]
    Klam = sum(lrow @ m0.K(z) @ h * np.exp(-1j * f) for z, f in zip(ring, phi)) / (N * r)
    K0 = m0.K(lam0); Dn = [(m.K(lam0) - K0) / m.e for m in ms]; K1 = (8 * Dn[0] - 6 * Dn[1] + Dn[2]) / 3
    dl = -(lrow @ K1 @ h) / Klam
    ref = {r_["points"] + "/" + r_["constant"]: r_ for r_ in csv.DictReader(open(os.path.join(HERE, "..", "..", "hp", "data", "gamma_form_s_fit.csv")))}["all/free"]
    a1 = float(ref["a1"]); print(f"  <l, K_lam h> = {Klam:.6e}, <l, K1 h> = {(lrow @ K1 @ h):.6e}")
    print(f"  d lam/d e at D = infinity: {dl.real:.10f} {dl.imag:+.1e}i;  a1 of hp/data/gamma_form_s_fit.csv: {a1:.10f};  difference {dl.real - a1:+.2e} ({abs(dl.real / a1 - 1):.1e} relative)")
    # the zeros themselves, against the fit through a2 (n = D - 2); mode_pilot.zero is the secant search on 1/(a F^-1 b)
    rng = np.random.default_rng(361); a2, a3 = float(ref["a2"]), float(ref["a3"]); rows = []
    for n, m in zip(ns, ms):
        z = mp.zero(m, 2.0 + a1 / n, rng); fit = a1 / n + a2 / n ** 2 + a3 / n ** 3; rows.append((n, z.real - 2, fit))
        print(f"  n {n}: zero - 2 = {z.real - 2:.12e} {z.imag:+.0e}i, fit {fit:.12e}, difference {z.real - 2 - fit:+.1e}, (zero - 2) n = {(z.real - 2) * n:.9f}")
    check(f"d lam / d e within 1e-6 of a1 (relative {abs(dl.real / a1 - 1):.1e})", abs(dl.real / a1 - 1) < 1e-6)
    check("(zero - 2) n within 1e-8 of the fit through a3", all(abs(x - f) * n < 1e-8 for n, x, f in rows))
    csv_out(("first", "D = infinity", f"{dl.real:.10f}", f"d lam/d e from <l,K1 h>/<l,K_lam h>; a1 {a1:.10f}; block {J},{M}; mutate {mutate}"))


def csv_out(*rows):
    if "csv" not in kw: return
    new = not os.path.exists(kw["csv"])
    with open(kw["csv"], "a") as fh:
        fh.write("kind,where,value,note\n" if new else "")
        for r_ in rows: fh.write(",".join(str(v).replace(",", ";") for v in r_) + "\n")


COMMANDS = {"form": form, "first": first}


def main():
    global a_
    a_ = a = [v for v in sys.argv[1:] if not v.startswith("--")]
    assert a and a[0] in COMMANDS, __doc__
    COMMANDS[a[0]](); print("all ok" if not bad else f"{bad} checks failed"); return 1 if bad else 0


if __name__ == "__main__": sys.exit(main())
