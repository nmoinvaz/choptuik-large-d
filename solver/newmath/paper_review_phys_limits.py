#!/usr/bin/env python3
"""Referee's direct solves of the echoing solutions 1 to 11 at D = infinity. No stored field is read: each solution starts from two numbers, A, the size
of the first harmonic of Y(0,theta), and omega, rounded to four or five digits (START below).

  python3 paper_review_phys_limits.py [--to=11] [--runs=10:33,10:41,22:41] [--csv=FILE] [--save=DIR] [--from=S] [--trace] [--matrix=33] [--exact] [--trend=160] [--mutate=second|start|weight]
Equations at e = 0 (paper/math, App. A): Y = A(c Z), Z = B(c Y), c = exp(1/4 int Y^2 du), as series in u to the power J with odd harmonics to M.
 1 Solution 1 by Newton with 1, 3, 5, 9 harmonics, in double precision.
 2 From solution s - 1 to s: (A, omega) moves in a straight line to START[s], with the last equation (power J, first harmonic) left open, so that the
   first harmonic grows freely there. Powers to 0.6 J with J from order(), M = 21.
 3 The same solve with 33 harmonics, for J + 10, J + 20, .... Once
   the change of (A, omega) that would close the open equation is below 1e-4 it is made, until it is below 1e-6 for two J in a row. Then all
   equations are closed.
 4 The runs dJ:M, with the powers to J + dJ and the harmonics to M. The period of each, its change from the run before, and the difference from
   ladder_law_solutions.csv (KNOWN).
At 240 bits (python-flint) products and exp are formed at N theta of half a period. The Newton matrix is in double-double (paper_review_phys_powers.py), for the harmonics
to 33 (--matrix=); beyond them it is the identity.
Shared with the ladder's program (solver/inner_conv/ladder_climb.py): the equations, START, the scale RADIUS of the powers (its column a), and order(), the
rule of notes/LADDER_LAW.md for the least J. No code. --save writes the field of the last run in 60 digits to DIR/sol<s>.npz, --from=S goes on from DIR/sol<S-1>.npz. --again=S
takes DIR/sol<S>.npz (or DIR/<--field>.npz) and makes the runs only, with J itself in place of dJ; from a field walk<S> or held<S>_<J>_<M> it goes on where
that solve stopped. --close makes the runs by held solves only (closed), for the solutions whose free matrix is too close to singular for double-double: from
--extra=30 powers above the rule, reached in steps of 20, or by --path=J:M,..., where a pair that does not converge in --tries=60 steps is passed over.
--exact takes true Newton steps, with the double-double matrix as the preconditioner. --open=H leaves the last equation of harmonic H open instead of the
first, and --scan prints the size of the first held step for each H.
--trend=J1 replaces step 2: the field is the parabola through the three solutions before, to the power J1 (for 11, where the walk ends on a field that is
not near a solution).
The changes are estimates of the error, not bounds. Exit 1 if a run does not converge, if omega ends more than 1e-3 from its start (relative), or if the
last run is further from KNOWN than 1e-6.
Controls, exit 1: second (2 T + 2 taken as 2 T + 2.0001 in the equation of Z at 240 bits), start (every omega in START but the first off by 3%; with --most=40, which
ends the third stage 40 powers above the rule, it takes 3 minutes), nofloor (a held solve does not stop at the floor of its steps and uses up all 60; after
--to=1 --runs=10:21 --save=DIR, with --again=1 --close --bits=186 --runs=60:21 --move=1e-13 --save=DIR, which exits 0 without the mutation).
weight (1/4 taken as 1/4 (1 + 1e-4)) is not a control: it only rescales Y, so A moves by -5e-5 of itself and the periods must stay as they are (exit 0)."""
import csv
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np
from flint import arb, arb_mat, arb_series, ctx

from paper_review_phys_powers import Powers

HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "paper_review_math_num.py")).read(); env = {"__name__": "part"}
old = sys.argv; sys.argv = ["x"]; exec(src[: src.index("\nrho = 41 / 1024")], env); sys.argv = old; Sys = env["Sys"]
opt = dict((v[2:].split("=", 1) + ["1"])[:2] for v in sys.argv[1:] if v.startswith("--")); mut = opt.get("mutate", ""); ctx.prec = int(opt.get("bits", "240")); W1 = 3.82213590495805; np.seterr(all="ignore")
START = {1: (2.7192, 1.0), 2: (3.6685, 1.0988), 3: (4.3652, 1.1867), 4: (4.9397, 1.2659), 5: (5.4394, 1.3384), 6: (5.887, 1.4056), 7: (6.296, 1.4686), 8: (6.6745, 1.52824),
         9: (7.0297, 1.58459), 10: (7.3641, 1.63839), 11: (7.6812, 1.68992)}
if mut == "start": START = {k: (a, w * (1.03 if k > 1 else 1)) for k, (a, w) in START.items()}
RADIUS = {1: .0744, 2: .0473, 3: .0355, 4: .0287, 5: .0242, 6: .0210, 7: .0186, 8: .0167, 9: .0152, 10: .0139, 11: .0128}
KNOWN = {1: "1.6438937451253575137228694", 2: "1.496022781007737448646148", 3: "1.3852986176814631453387461", 4: "1.2986142107235038465428767", 5: "1.2282123363690319647066331", 6: "1.1694176447850851446464105", 7: "1.1192519034455138389471891", 8: "1.0757192556054054797637937",
         9: "1.0374245029912857064249068", 10: "1.0033578250455291978641586", 11: "0.97276694453826477712344336"}

SC = float(opt.get("scale", 0.75)); OPEN = [int(opt.get("open", "1")) // 2]


def order(R, w): return next(j for j in range(30, 400) if (j * math.log(2 * R) + math.lgamma(j + 1) + math.pi * w / 2 + 15.573 - 1.016 * w * w) / 1.2543 > 12)


def grid(Y, S, T):
    N = np.zeros((T.J + 1, 2 * T.L + 1), complex); j = min(S.J, T.J) + 1; l = min(S.L, T.L); N[:j, T.L - l: T.L + l + 1] = Y[:j, S.L - l: S.L + l + 1] * ((T.rho / S.rho) ** np.arange(j))[:, None]; N[:, abs(T.mu[0]) > T.M] = 0; return N


def keep(name, y, w, rho):
    h = len(y[0]) // 2; text = lambda k: np.array([[v[i + k].str(60, radius=False) for i in range(h)] for v in y])
    np.savez(os.path.join(opt["save"], name + ".npz"), Y=np.array([[float(v[i]) + 1j * float(v[i + h]) for i in range(h)] for v in y]), re=text(0), im=text(h), w=w.str(60, radius=False), rho=rho)


def exact(rho0, y0, w, J, M, N, hold=False, most=60):
    """Newton from the field y0 with residuals at ctx.prec bits and the matrix of Powers. With --exact, steps above 1e-4 are true
    Newton steps (newton). Below 1e-4 the last steps are combined (mixed), which
    makes up for the directions in which double-double is not enough"""
    ctx.cap = J + 2; ms = list(range(1, M + 1, 2)); H = len(ms); Mm = min(M, int(opt.get("matrix", 33))); h = (Mm + 1) // 2; inside = np.r_[:h, H: H + h]; L = 2 * Mm + 2; pi = arb.pi(); rho = arb(rho0); quarter = arb(1) / 4 * (1 + (arb("1e-4") if mut == "weight" else 0)); second = 2 + (arb("1e-4") if mut == "second" else 0); mid = lambda s, n: (lambda v: v + [arb(0)] * (n - len(v)))([x.mid() for x in s.coeffs()][:n])
    cos = [[(pi * m * k / N).cos().mid() for k in range(N)] for m in ms]; sin = [[(pi * m * k / N).sin().mid() for k in range(N)] for m in ms]
    TO = arb_mat([[2 * v for v in x] for x in cos] + [[-2 * v for v in x] for x in sin]); BACK = arb_mat([[cos[i][k] / N for i in range(H)] + [-sin[i][k] / N for i in range(H)] for k in range(N)])
    values = lambda y: (arb_mat(y) * TO).table(); harmonics = lambda rows: [[v.mid() for v in x] for x in (arb_mat(rows) * BACK).table()]

    def div(y, f, j0, w):
        out = []
        for j, v in enumerate(y):
            a = 2 * j + j0; g = f(j); p, q = [], []
            for h, m in enumerate(ms): e = m * w; d = g / (a * a + e * e); p.append(((v[h] * a + v[h + H] * e) * d).mid()); q.append(((v[h + H] * a - v[h] * e) * d).mid())
            out.append(p + q)
        return out

    def two(x): h = float(x); return h, float(x - arb(h))

    def table(v, ms):              # harmonics ms by power in double-double, from the values v[theta][power]
        t = (arb_mat([[x[j] for x in v] for j in range(J + 1)]) * arb_mat([[(pi * m * k / N).cos().mid() / N for m in ms] + [-(pi * m * k / N).sin().mid() / N for m in ms] for k in range(N)])).table(); o = np.zeros((4, J + 1, L + 1)); h = len(ms)
        for j in range(J + 1):
            for i, m in enumerate(ms): o[:2, j, m], o[2:, j, m] = two(t[j][i]), two(t[j][i + h])
        return o

    def rest(y, w, want=False):
        val = values(y); cs, W, P = [], [], []
        for k in range(N): s = arb_series([v[k].mid() for v in val]); cs.append(arb_series(mid(((s * s).integral() * rho * quarter).exp(), J + 2))); W.append(mid(cs[-1] * s, J + 1))
        z = values(div(harmonics([[v[j] for v in W] for j in range(1, J + 1)]), lambda j: 2 * (j + 1) / rho, second, w))
        for k in range(N): P.append(mid(cs[k] * arb_series([v[k].mid() for v in z]), J + 1))
        if want: odd = range(1, L, 2); turn = lambda v: [[x[k].mid() for x in v] + [arb(0)] * (J + 1 - len(v)) for k in range(N)]; return [table(v, o) for v, o in ((turn(val), odd), ([mid(c, J + 1) for c in cs], range(0, L + 1, 2)), (W, odd), (P, odd), (turn(z), odd))]
        return [[(p - q).mid() for p, q in zip(s, t)] for s, t in zip(y, div(harmonics([[v[j] for v in P] for j in range(J + 1)]), lambda j: arb(1), 1, w))]
    y = [[arb(0)] * (2 * H) for _ in range(J + 1)]; sizes = []; k = len(y0[0]) // 2
    for j in range(min(J + 1, len(y0))):
        for h in range(min(k, H)): y[j][h], y[j][h + H] = y0[j][h], y0[j][h + k]

    def form(y, w): f = rest(y, w, True); h, l = two(w); field = lambda t: [np.concatenate([t[n][:, 1: Mm + 1: 2], t[n + 2][:, 1: Mm + 1: 2]], 1) for n in (0, 1)]; return Powers(f, J, Mm, rho0, Fraction(h) + Fraction(l)), field(f[0]), field(f[4])

    def step(y, w, hold=hold): return pre(rest(y, w), hold)

    def pre(r, hold=hold):
        r = [list(v) for v in r]; lin[0].open = OPEN[0]
        if hold: r[J][OPEN[0]] = r[J][H + OPEN[0]] = arb(0)
        size = max(abs(float(v)) for x in r for v in x); sc = arb(2) ** int(math.log2(size)) if size else arb(1); f = np.array([[two(v / sc) for v in x] for x in r]).transpose(2, 0, 1)
        f = f[:, :, inside]; x, dw = lin[0].held(f) if hold else lin[0].newton(f, lin[1], lin[2]); o = [list(v) for v in r]
        for j in range(J + 1):
            for a, b in zip(inside, x[j]): o[j][a] = arb(float(b)) * sc
        return o, arb(float(dw)) * sc, max(size, float(sc) * max(abs(x).max(), abs(dw)))
    go = lambda y, x, t: [[(a - t * b).mid() for a, b in zip(p, q)] for p, q in zip(y, x)]; old = np.inf; lin = form(y, w); flat = lambda y, w: [v for p in y for v in p] + [w]; made = 0; start = None; past = []

    def mixed(y, w, x, dw):
        """the next point from this step and the last ones: the combination with the smallest step (Anderson 1965)"""
        a, f = flat(y, w), flat(x, dw); past.append((a, f)); del past[:-15]; k = len(past) - 1
        if k == 0: return go(y, x, arb(1)), (w - dw).mid()
        F = [[(u - v).mid() for u, v in zip(f, q)] for _, q in past[:-1]]; dot = lambda p, q: sum((u * v for u, v in zip(p, q)), arb(0)).mid()
        try: g = arb_mat([[dot(p, q) for q in F] for p in F]).solve(arb_mat([[dot(p, f)] for p in F]))
        except ZeroDivisionError: del past[:-1]; return go(y, x, arb(1)), (w - dw).mid()
        o = [(u - v).mid() for u, v in zip(a, f)]
        for n in range(k): t = g[n, 0].mid(); o = [(u - t * ((p - q) - d)).mid() for u, p, q, d in zip(o, a, past[n][0], F[n])]
        return [o[2 * H * j: 2 * H * (j + 1)] for j in range(J + 1)], o[-1]

    def newton(y, w):
        """the Newton step itself: the matrix of Powers only preconditions, and the derivative is a difference of 1e-30 at 240 bits"""
        nonlocal past
        r0 = rest(y, w); x, dw, n = pre(r0); old, past = past, []
        for k in range(40):
            size = max(max(abs(float(v)) for p in x for v in p), abs(float(dw))); h = arb("1e-30") / arb(size); r1 = rest(go(y, x, -h), (w + h * dw).mid())
            e, de, m = pre([[((b - a) / h - a).mid() for a, b in zip(p, q)] for p, q in zip(r0, r1)])
            if m < 1e-3 * size or not np.isfinite(m): break
            x, dw = mixed(x, dw, e, de)
        past = old; return x, dw, size, k, m
    if "scan" in opt and hold:                          # the size of the first step for each choice of the open equation
        r0 = rest(y, w); o = OPEN[0]; sizes = []
        for OPEN[0] in range(h): sizes.append(pre(r0)[2])
        OPEN[0] = o; print(f"        J {J}, M {M}: first step with the equation of harmonic 1, 3, 5, ... open: " + " ".join(f"{v:.0e}" for v in sizes), flush=True)
    for it in range(most):
        x, dw, n = step(y, w)
        if n < (1e-34 if hold == "open" else 1e-25 if hold else 1e-32) or not np.isfinite(n): break
        if hold == "open" and n < 1e-30 and n > 0.1 * old and mut != "nofloor": break              # the floor of the arithmetic at this J
        start = start or n; made += 1
        if it and (n > 0.1 * old if n > 1e-4 else made > 12 and n > 1e-3 * start): lin = form(y, w); x, dw, n = step(y, w); start, made = n, 0; past.clear()
        t = 1.0
        if n > 1e-4 and "exact" in opt:
            x, dw, n, k, m = newton(y, w); past.clear(); y2, w2 = go(y, x, arb(1)), (w - dw).mid()
            if "trace" in opt: print(f"          exact step: |dx| {n:.1e}, {k} corrections, left {m:.0e}", flush=True)
        elif n > 1e-4:
            y2, w2 = go(y, x, arb(1)), (w - dw).mid(); n2 = step(y2, w2)[2] if n > 1e-3 else 0; past.clear()
            while n2 > (1 - t / 4) * n and t > 0.01: t /= 2; y2, w2 = go(y, x, arb(t)), (w - arb(t) * dw).mid(); n2 = step(y2, w2)[2]
        else: y2, w2 = mixed(y, w, x, dw)
        if "trace" in opt: print(f"        step {it}: |dx| {n:.1e}, t {t:.2g}, Delta {float(2 * pi / w2):.14f}", flush=True)
        y, w, old = y2, w2, n
    if hold == "open": v = rest(y, w)[J]; return y, [v[OPEN[0]], v[H + OPEN[0]]], n, it
    if hold: lin = form(y, w); last = n; x, dw, n = step(y, w, False); return y, float(x[0][H]), float(dw), last, it
    if "save" in opt: keep(f"sol{s}", y, w, rho0)
    return 2 * pi / w, n, it, -float(y[0][H]), y, w


def closed(rho, y, w, J, M, N):
    """the same solution by held solves only. The open equation is evaluated at 240 bits and its two real parts are brought to zero by Broyden's method in
    A and omega, from two differences of 1e-7 (--move=); no matrix that contains A and omega is solved in double-double. A held solve has to end
    below 1e-34 or at its floor; one that uses up its 60 steps fails"""
    def at(u):
        nonlocal y
        t = time.time(); y[0][len(y[0]) // 2] = u[0]; y, f, last, it = exact(rho, y, u[1], J, M, N, "open")
        print(f"        J {J}, M {M}: held at omega {float(u[1]):.13f}, last step {last:.0e} after {it}, open equation {max(abs(float(v)) for v in f):.2e}  ({time.time() - t:.0f} s)", flush=True); good.append(last < 1e-30 and it < 59); return f
    good = []; u = [y[0][len(y[0]) // 2], w]; f = at(u); e = arb(opt.get("move", "1e-7")); c = [[(a - b) / e for a, b in zip(at([(v + e * (i == k)).mid() for i, v in enumerate(u)]), f)] for k in (0, 1)]; G = [[c[0][0], c[1][0]], [c[0][1], c[1][1]]]; n = 1.0
    for it in range(1, 11):
        q = G[0][0] * G[1][1] - G[0][1] * G[1][0]; d = [((f[0] * G[1][1] - f[1] * G[0][1]) / q).mid(), ((f[1] * G[0][0] - f[0] * G[1][0]) / q).mid()]; n = max(abs(float(v)) for v in d); size = arb(min(1.0, 0.003 / n)); d = [(v * size).mid() for v in d]
        u = [(a - b).mid() for a, b in zip(u, d)]; g = at(u); s2 = d[0] * d[0] + d[1] * d[1]; miss = [(g[i] - f[i] + G[i][0] * d[0] + G[i][1] * d[1]) / s2 for i in (0, 1)]; G = [[(G[i][k] - miss[i] * d[k]).mid() for k in (0, 1)] for i in (0, 1)]; f = g
        print(f"        moved A by {float(d[0]):.1e}, omega by {-float(d[1]):.1e}: Delta {float(2 * arb.pi() / u[1]):.16f}", flush=True)
        if n < 1e-13 or not all(good): break
    w = u[1]; n = n if all(good) else 1.0
    if "save" in opt and n < 1e-12: keep(f"sol{s}", y, w, rho)
    return 2 * arb.pi() / w, n, it, -float(y[0][len(y[0]) // 2]), y, w


bad = 0; rows = [["solution", "M", "J", "N", "Delta", "last_step", "steps", "A", "omega", "A_moved", "omega_moved", "change", "minus_ladder", "seconds"]]; t0 = time.time()
S = Sys(16, 1, 12, 0.45 * RADIUS[1], 0.0); A, w = START[1]; w *= W1; mu = S.mu[0]; mul = lambda p, r: np.convolve(p, r)[S.L: 3 * S.L + 1]; Y = np.zeros((17, 2 * S.L + 1), complex); Y[0, S.L + 1] = -1j * A; Y[0, S.L - 1] = 1j * A; c = np.zeros_like(Y); c[0, S.L] = 1; Z = np.zeros_like(Y)
for j in range(16):                                   # the power series of one harmonic
    Z[j] = (2 * j + 1 + 1j * mu * w) * Y[j] - sum((mul(c[i], Z[j - i]) for i in range(1, j + 1)), 0 * Y[0]); c[j + 1] = sum(mul(sum(mul(Y[i], Y[k - i]) for i in range(k + 1)), c[j - k]) for k in range(j + 1)) / 4 / (j + 1)
    Y[j + 1] = ((2 * j + 2 + 1j * mu * w) / (2 * (j + 1)) * Z[j] - sum((mul(c[i], Y[j + 1 - i]) for i in range(1, j + 2)), 0 * Y[0])) * (abs(mu) == 1)
Y = Y * S.rho ** S.j; first = int(opt.get("from", "1"))
for J, M in ((20, 3), (24, 5), (30, 9)): T = Sys(J, M, M + 13, S.rho, 0.0); F, d = T.newton(grid(Y, S, T), w, steps=14); S, Y, w = T, F["Y"], F["w"]
H = (S.M + 1) // 2; y = [[arb(float(v)) for v in np.append(x[S.L + 1: S.L + S.M + 1: 2].real, x[S.L + 1: S.L + S.M + 1: 2].imag)] for x in Y]; w = arb(w); rho = S.rho
if first > 1:                                         # this program's own field of the solution before
    z = np.load(os.path.join(opt["save"], f"sol{first - 1}.npz")); y = [[arb(str(v)) for v in np.append(a, b)] for a, b in zip(z["re"], z["im"])]; w = arb(str(z["w"])); rho = float(z["rho"])
for s in range(first, int(opt.get("to", "11")) + 1) if "again" not in opt else [int(opt["again"])]:
    t1 = time.time(); A1, w1 = START[s][0], START[s][1] * W1; J = order(RADIUS[s], w1); new = SC * RADIUS[s]; y = [[(v * (arb(new) / arb(rho)) ** j).mid() for v in x] for j, x in enumerate(y[: int(0.6 * J) + 1])]; rho = new; m = len(y[0]) // 2; A0 = -y[0][m]; w0 = w
    show = lambda text: print(f"      solution {s} {text}  ({time.time() - t1:.0f} s)", flush=True); x, h, conv = 0.0, 0.25, True
    if "trend" in opt:                                    # the field from the parabola through this program's last three, with the powers of u/(0.6/A^2)
        J1 = int(opt["trend"]); Y = np.zeros((J1 + 1, 17), complex); new = 0.6 / A1 ** 2; J = J if "path" in opt else 0
        for c, k in ((3, s - 1), (-3, s - 2), (1, s - 3)): z = np.load(os.path.join(opt["save"], f"sol{k}.npz")); Y += c * z["Y"][: J1 + 1, :17] * (0.6 / abs(z["Y"][0, 0]) ** 2 / float(z["rho"])) ** np.arange(J1 + 1)[:, None]
        Y[0, 0] = -1j * A1; y = [[arb(float(v)) for v in np.append(a.real, a.imag)] for a in Y]; w = arb(w1); rho = new; x = 1.0
    if "again" in opt: z = np.load(os.path.join(opt["save"], opt.get("field", f"sol{s}") + ".npz")); y = [[arb(str(v)) for v in np.append(a, b)] for a, b in zip(z["re"], z["im"])]; w = arb(str(z["w"])); rho = float(z["rho"]); x = 1.0; J = J if opt.get("field", "")[:4] in ("walk", "held") else 0
    while x < 1 and J:                                      # the straight line in (A, omega)
        g = min(1.0, x + h); y1 = [list(v) for v in y]; m = len(y[0]) // 2; y1[0][m] = -(A0 + arb(g) * (A1 - A0)).mid(); y1, dA, dw, n, it = exact(rho, y1, (w0 + arb(g) * (w1 - w0)).mid(), int(0.6 * J), 21, 72, True, 25)
        if n < 1e-20: y, x = y1, g; show(f"walk {x:.3f}, J {int(0.6 * J)}, M 21: {it} steps")
        else: h /= 2; show(f"walk {g:.3f} does not converge ({n:.0e}), step halved")
        if h < 0.01: conv = False; break
    if not conv: bad += 1; print(f"FAIL  solution {s}: the walk stops"); break
    if J:
        w = arb(w1); J += 10; good = 0; J0 = J
        if "close" in opt:
            if "save" in opt: keep(f"walk{s}", y, w, rho)
            J = J0 + int(opt.get("extra", "30")); path = [tuple(map(int, v.split(":"))) for v in opt["path"].split(",")] if "path" in opt else [(j, 33) for j in range(J0 + int(opt.get("extra", "30")) % 20, J + 1, 20)]
            for j, M in path:
                y1, dA, dw, last, it = exact(rho, y, w, j, M, max(72, 3 * M + 5), True, int(opt.get("tries", "60"))); show(f"held, J {j}, M {M}: last step {last:.0e} after {it}, top power {max(abs(float(v)) for v in y1[j]):.0e}")
                if not last < 1e-20: continue
                y = y1; J = j
                if "save" in opt: keep(f"held{s}_{j}_{M}", y, w, rho)
            good = 2
        while J <= J0 + int(opt.get("most", "100")) and good < 2:                               # held at (A, omega) with 33 harmonics
            y, dA, dw, last, it = exact(rho, y, w, J, 33, 104, True)
            show(f"held, J {J}, M 33: top power {max(abs(float(v)) for v in y[J]):.0e}; at omega {float(w):.9f} the open equation asks for a change of A {dA:.1e}, of omega {-dw:.1e}")
            good = good + 1 if abs(dw) < 1e-6 * w1 else 0
            if good == 2: break
            if abs(dw) < 1e-4 * w1 and abs(dA) < 3e-4 * A1: y[0][len(y[0]) // 2] -= arb(dA); w = (w - arb(dw)).mid(); J += 10 if good else 0
            else: J += 10
        if good < 2: bad += 1; print(f"FAIL  solution {s}: the open equation does not close near omega {w1:.6f}"); break
        D, n, it, a, y, w = (closed if "close" in opt else exact)(rho, y, w, J, 33, 104); conv = n < (1e-12 if "close" in opt else 1e-30)
        print(("      " if conv else "FAIL  ") + f"solution {s} set free, J {J}, M 33: Delta {D.str(16, radius=False)}, A {a:.9f}, last step {n:.0e} after {it}  ({time.time() - t1:.0f} s)", flush=True)
        if not conv: bad += 1; break
    last = None
    for run in opt.get("runs", "10:33,10:41,22:41").split(","):
        dJ, M = map(int, run.split(":")); Jx = J + dJ; N = max(96, 3 * M + 5); t = time.time()
        D, n, it, a, y, w = (closed if "close" in opt else exact)(rho, y, w, Jx, M, N); dl = float(D - arb(KNOWN[s])); conv = n < (1e-12 if "close" in opt else 1e-30) and abs(float(2 * arb.pi() / D) / w1 - 1) < 1e-3; bad += not conv
        print(("ok    " if conv else "FAIL  ") + f"solution {s}, M {M}, J {Jx}, N {N}: Delta {D.str(32, radius=False)}, last step {n:.0e} after {it}, A {a:.9f}, change {float(D - last) if last is not None else 0:+.1e}, minus the ladder's {dl:+.2e}  ({time.time() - t:.0f} s)", flush=True)
        rows.append([s, M, Jx, N, D.str(36, radius=False), f"{n:.1e}", it, f"{a:.12f}", f"{float(2 * arb.pi() / D):.13f}", f"{a - A1:+.1e}", f"{float(2 * arb.pi() / D) - w1:+.1e}", "" if last is None else f"{float(D - last):+.1e}", f"{dl:+.2e}", f"{time.time() - t:.0f}"]); last = D
    if not abs(dl) < 1e-6: bad += 1; print("FAIL  the last run is further than 1e-6 from the ladder's period")
    if "csv" in opt:
        with open(opt["csv"], "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows(rows)
print(f"{bad} failures, {time.time() - t0:.0f} s"); sys.exit(1 if bad else 0)
