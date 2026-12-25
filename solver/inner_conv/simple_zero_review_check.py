#!/usr/bin/env python3
"""simple_zero_review_check.py: independent checks of proof/A_simple_zero.md (#360, review of P3 and P6).

Shares with simple_zero_check.py only the model (stokes_link_check.Model), the zero (stokes_link.zero) and the jump
integrator (lateral_np). Three parts:

    R0  leading matrix of the doubled system at u = 0, max |A0 (A0 - 1/2)| < 1e-30, at every odd M of --M (the note's check
        K0 runs M = 1, 3 only); the data are the constrained ones (C(0) = 1, V(0) = 0, dC(0) = 0, dV(0) = 0)
    R1  the jump's Jacobian by central differences at steps h, 2h, 4h; E = the larger successive difference bounds the error
        of J(h) (truncation or noise), and ||J(h)^-1|| E < 1/2 shows every matrix within E of it nonsingular. First on planted
        functions with a known Jacobian (E must exceed the true error; noise too large for the step, and a singular Jacobian,
        must fail), then with --real on the jump at the M = 1 and 3 zeros
    R2  the odd M the note covers, from data/trunc_cut.csv and the two truncation theorems (T: M >= 261, T': M >= 135, the
        second not reviewed), against the lists written in the note

    simple_zero_review_check.py [--M=1,3,5,7,9] [--real=1,3] [--mutate=NAME]      exit 1 when a criterion fails
    --mutate=dc0     R0 with dC(0) = 0.001 (the note's own `leading`; the doubled matrix must stop being diagonalizable)
    --vary=v0|dv0    R0 with V(0) or dV(0) = 0.01 instead: not a mutation, the criterion still holds (exit 0), so the leading
                     matrix is diagonalizable without V(0) = 0 and dV(0) = 0; only C(0) = 1 and dC(0) = 0 are used
    --mutate=noise   R1 planted function with noise 1e-3, as large as the step's signal (must fail)
    --mutate=singular   R1 planted function with two equal columns (must fail)
    --mutate=cover   R2 with M = 199 dropped from the closing list (must disagree with the note's list)
    --plant=jumpsign|dupcol [-- ARGS]   run simple_zero_check.py with one fault of this file's own planted in its source and
        pass ARGS to it (default --M=1): jumpsign, the jump taken as D[nu] + conj(D[-nu]); dupcol, the last column of the
        jump's Jacobian copied from the first. Exit 1 when simple_zero_check.py catches it, 0 when it does not
Needs no 80-bit longdouble."""
import csv
import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
for d in (here, os.path.join(here, "..", "inner_stokes"), os.path.join(here, "..", "proof")):
    sys.path.insert(0, d)
import mpmath as mp

from stokes_link_check import Model

NOTE_CLOSES = [1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 45, 61, 101, 199, 259]
T_FROM, TP_FROM = 261, 135


def leading(M, v0=0, dv0=0, dc0=0):
    """A0 of the doubled system (Z, W) at u = 0 by central differences at random data on the constraint surface; max |A0 (A0 - 1/2)|"""
    mp.mp.dps = 120
    mod = Model(M); rng = __import__("random").Random(7)
    r = lambda: mp.mpc(rng.uniform(-1, 1), rng.uniform(-1, 1))
    w, dw = mp.mpf("3.9"), mp.mpf("0.7")
    Y = {m: r() for m in mod.odd}; dY = {m: r() for m in mod.odd}
    C = {n: mp.mpc(1 if n == 0 else 0) for n in mod.even}
    dC = {n: mp.mpc(dc0) if n == 2 else mp.mpc(0) for n in mod.even}
    S = {m: (1 + 1j * m * w) * Y[m] + v0 for m in mod.odd}
    dS = {m: (1 + 1j * m * w) * dY[m] + 1j * m * dw * Y[m] + dv0 for m in mod.odd}
    Z = mod.pack(Y, S, C); W = mod.pack(dY, dS, dC); n = mod.n
    h, e = mp.mpf("1e-25"), mp.mpf("1e-25")

    def doubled(X):
        z, v = X[:n], X[n:]
        hp = mod.H(0, [a + e * b for a, b in zip(z, v)], w + e * dw); hm = mod.H(0, [a - e * b for a, b in zip(z, v)], w - e * dw)
        return mod.H(0, z, w) + [(a - b) / (2 * e) for a, b in zip(hp, hm)]

    X0 = Z + W; A0 = mp.matrix(2 * n, 2 * n)
    for k in range(2 * n):
        p, m = list(X0), list(X0); p[k] += h; m[k] -= h
        fp, fm = doubled(p), doubled(m)
        for i in range(2 * n):
            A0[i, k] = (fp[i] - fm[i]) / (2 * h)
    return max(abs(x) for x in A0 * (A0 - mp.eye(2 * n) / 2))


def jacobian_estimate(gfun, p, h):
    """(J(h), E, ratio, neumann): E = the larger of ||J(2h) - J(h)|| and ||J(4h) - J(2h)||, which bounds the error of J(h)
    whether it is truncation (error about a third of the first difference) or noise (about the first difference, as it
    grows like 1/h); ratio = ||J(4h) - J(2h)|| / ||J(2h) - J(h)|| (4 for truncation, 1/2 to 1 for noise); neumann = ||J(h)^-1|| E,
    below 1 only if every matrix within E of J(h) is nonsingular"""
    n = len(p)

    def jac(step):
        cols = []
        for k in range(n):
            a, b = list(p), list(p); a[k] += step; b[k] -= step
            cols.append([(x - y) / (2 * step) for x, y in zip(gfun(a), gfun(b))])
        return mp.matrix([[cols[k][i] for k in range(n)] for i in range(len(cols[0]))])

    J1, J2, J4 = jac(h), jac(2 * h), jac(4 * h)
    n1, n2 = mp.mnorm(J2 - J1, mp.inf), mp.mnorm(J4 - J2, mp.inf)
    E = max(n1, n2)
    try:
        nm = mp.mnorm(mp.inverse(J1), mp.inf) * E
    except ZeroDivisionError:
        nm = mp.inf
    return J1, E, float(n2 / n1) if n1 > 0 else float("inf"), float(nm)


def planted(kind):
    """g: R^3 -> R^3 with Jacobian J0 at the origin and a cubic error; noisy: a deterministic wiggle of size 1e-6 (noisy_large:
    1e-3, which the criterion must not accept at h = 1e-3); singular: two equal columns in J0"""
    J0 = [[2.0, 0.3, -0.1], [0.2, 1.5, 0.4], [-0.3, 0.1, 1.0]]
    if kind == "singular":
        J0 = [[2.0, 2.0, -0.1], [0.2, 0.2, 0.4], [-0.3, -0.3, 1.0]]
    amp = {"noisy": 1e-6, "noisy_large": 1e-3}.get(kind, 0)

    def g(q):
        out = [sum(J0[i][k] * q[k] for k in range(3)) + 5 * q[i] ** 3 + q[(i + 1) % 3] ** 2 * q[i] for i in range(3)]
        return [o + amp * mp.sin(1e7 * sum(q) * (i + 1)) for i, o in enumerate(out)]
    return g, mp.matrix(J0)


def r1(mutate, real, fails, say):
    """a case passes when E is no smaller than the true error of J(h) and the Neumann number is below 1/2"""
    def case(kind):
        g, J0 = planted(kind)
        J1, E, ratio, nm = jacobian_estimate(g, [0.0, 0.0, 0.0], mp.mpf("1e-3"))
        err = float(mp.mnorm(J1 - J0, mp.inf))
        say(f"R1 planted_{kind} true_error {err:.3e} E {float(E):.3e} ratio {ratio:.3g} neumann {nm:.3g}")
        return err <= float(E) and nm < 0.5
    kind = {"noise": "noisy_large", "singular": "singular"}.get(mutate)
    if mutate:
        if not case(kind):
            fails.append(f"R1:planted_{kind}")
        return
    for k in ("smooth", "noisy"):
        if not case(k):
            fails.append(f"R1:planted_{k}")
    for k in ("noisy_large", "singular"):
        if case(k):
            fails.append(f"R1:control_{k}_passed")
    for M in real:
        import simple_zero_check as SZ
        import stokes_link as SL
        from flint import ctx
        ctx.prec = 300; mp.mp.dps = 90
        _, D0, w, _ = SL.zero(M, 300, 80)
        w_inf = SL.W0_arb()
        p = [-float(D0[0].imag.mid()), float((w / w_inf).mid())] + ([-float(D0[1].imag.mid()), float(D0[1].real.mid())] if M == 3 else [])
        h = SZ.JUMP_STEP[M]
        Js = [SZ.jump_jacobian(M, p, float(w_inf.mid()), s * h, 0.2)[1] for s in (1, 2, 4)]
        n1, n2 = mp.mnorm(Js[1] - Js[0], mp.inf), mp.mnorm(Js[2] - Js[1], mp.inf)
        E = max(n1, n2); nm = float(mp.mnorm(mp.inverse(Js[0]), mp.inf) * E)
        say(f"R1 M {M} step {h:g} |J(2h)-J(h)| {float(n1):.3e} |J(4h)-J(2h)| {float(n2):.3e} ratio {float(n2 / n1):.3g} neumann {nm:.3g}")
        if not nm < 0.5:
            fails.append(f"R1:M{M}")


def r2(mutate, fails, say):
    rows = list(csv.DictReader(open(os.path.join(here, "data", "trunc_cut.csv"))))
    closes = sorted(int(r["M"]) for r in rows if r["closes"] == "True")
    if mutate == "cover":
        closes = [m for m in closes if m != 199]
    say(f"R2 closing runs: {closes}")
    ok = closes == NOTE_CLOSES
    say(f"R2 the note's list {'matches' if ok else 'DIFFERS'} the csv")
    if not ok:
        fails.append("R2:list")
    top = max(closes)
    gaps = [m for m in range(1, 2 * TP_FROM, 2) if m not in closes and m < TP_FROM]
    say(f"R2 odd M below {TP_FROM} with no run and no theorem: {gaps}")
    say(f"R2 T' covers odd M >= {TP_FROM} (reviewed: A_all_truncation2_review.md), T covers odd M >= {T_FROM} (reviewed); largest run {top}")


PLANTS = {
    "jumpsign": ("J = [D[nu] - np.conj(D[-nu])", "J = [D[nu] + np.conj(D[-nu])"),
    "dupcol": ("cols.append([(x - y) / (2 * h) for x, y in zip(g(a), g(b))])",
               "cols.append(cols[0] if k == len(p) - 1 else [(x - y) / (2 * h) for x, y in zip(g(a), g(b))])"),
}


def plant(name, args):
    path = os.path.join(here, "simple_zero_check.py"); src = open(path).read(); old, new = PLANTS[name]
    assert src.count(old) == 1
    ns = {"__name__": "simple_zero_check_planted", "__file__": path}
    exec(compile(src.replace(old, new), path, "exec"), ns)
    sys.argv = [path] + (args or ["--M=1"]); ns["main"]()


def main():
    if len(sys.argv) > 1 and sys.argv[1].startswith("--plant="):
        rest = sys.argv[2:]; plant(sys.argv[1].split("=", 1)[1], rest[1:] if rest[:1] == ["--"] else rest)
    opt = dict(M="1,3,5,7,9", real="", mutate=None, vary=None)
    for a in sys.argv[1:]:
        k, _, v = a.lstrip("-").partition("=")
        if k not in opt:
            raise SystemExit(__doc__)
        opt[k] = v
    if opt["mutate"] not in (None, "dc0", "noise", "singular", "cover") or opt["vary"] not in (None, "v0", "dv0"):
        raise SystemExit(__doc__)
    mut, fails = opt["mutate"], []
    say = lambda s: print(s, flush=True)
    if mut in (None, "dc0"):
        for M in (int(x) for x in opt["M"].split(",")):
            x = leading(M, v0=mp.mpf("0.01") if opt["vary"] == "v0" else 0, dv0=mp.mpf("0.01") if opt["vary"] == "dv0" else 0,
                        dc0=mp.mpf("0.001") if mut == "dc0" else 0)
            say(f"R0 M {M} max_abs_A0_A0_minus_half {mp.nstr(x, 3)}")
            if not x < 1e-30:
                fails.append(f"R0:M{M}")
    if mut in (None, "noise", "singular"):
        r1(mut, [int(x) for x in opt["real"].split(",") if x], fails, say)
    if mut in (None, "cover"):
        r2(mut, fails, say)
    say(f"{len(fails)} criteria failed: {' '.join(fails)}" if fails else "all criteria passed")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
