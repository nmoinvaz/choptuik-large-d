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


COMMANDS = {"form": form}


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    assert a and a[0] in COMMANDS, __doc__
    COMMANDS[a[0]](); print("all ok" if not bad else f"{bad} checks failed"); return 1 if bad else 0


if __name__ == "__main__": sys.exit(main())
