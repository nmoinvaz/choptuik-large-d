#!/usr/bin/env python3
"""A numerical test of item (M) of proof/B1_ustar.md (#366), NOT a proof: one solution of the exact M = 1 outer system,
continued from one point z_s = s0 e^{i alpha} of the arc along different routes to u*; the end values must agree if the
solution is analytic on the region R_out between the routes (proof/B1_ustar_M.md section 5).

The model is b5_system.Model.f_eps (the exact rates in the state (P, Phi, C, vartheta)) with the b-mode vartheta slaved to
first order, vartheta = eps (-E0 + z [QQ]/2 - [P Phi]), as b5_path.py does: the exact vartheta row has the rate n/(2z) and
cannot be integrated at n = e^70. So the system integrated is the slow-manifold system, which is analytic and equals the exact one
up to O(eps^2) in the rates; "Y+" here means a solution of that system with data close to Y+ (the inner series at z_s plus a
free fast-mode admixture of size --amp, relative, 1e-14 by default: lemma S's tube is 2.7e-16 on the path). The routes:
  R1  gamma' of chain B: the ray arg z = alpha from s0 to r1, then the spiral |z| = u* e^{-c theta}, theta from alpha to 0
  R2  the arc |z| = s0 from arg alpha to 0, then the real segment [s0, u*]
  R3  the ray to r1b = 0.0087, then the spiral through u* (another spiral)
  R4  the arc to theta = 0.9, the ray arg z = 0.9 out to the spiral of R1, then that spiral
  R5  the arc to theta_s = ln(u*/s0)/0.5, then the spiral c = 0.5 (a spiral from the arc)
Integrator: Bulirsch-Stoer (Gragg midpoint, 12 columns) in mpmath, a step of |Delta U| <= --hu = 0.25 in U = 1/z.

    python3 b1_ustar_M_routes.py run --route=R2 --out=<folder> [--n=70] [--amp=1e-14] [--dps=60] [--hu=0.25]
            [--mutate=data|pole] [--tag=NAME]
    python3 b1_ustar_M_routes.py compare --out=<folder> [--tol=1e-30] [--mutate=...] [--json=<record>]      exit 0: every route agrees
    python3 b1_ustar_M_routes.py selftest   the integrator on a scalar problem with a known answer, 
--mutate=data: the start data of R2 change by 1e-25 (relative); --mutate=pole: a simple pole of residue 1e-20 planted in the
Phi rows at z_c = 0.0095 e^{0.6 i}, inside R_out between R1 and R2 (every route gets it). Each must make `compare` exit 1.
Needs python-flint 0.9.0 and mpmath. No 80-bit longdouble. Run under nice -n 10. ln n = --n (default 70).
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
CMD = next((a for a in sys.argv[1:] if not a.startswith("--")), "")
MUT = OPTS.get("mutate")
import mpmath as mp  # noqa: E402

DPS = int(OPTS.get("dps", "60"))
sys.argv = [sys.argv[0]]                      # b5_numeric parses argv at import
import b5_system as BS  # noqa: E402

ODD, EVEN = BS.ODD, BS.EVEN
with mp.workdps(DPS):
    U_STAR, R1, S0 = mp.mpf("0.01199025"), mp.mpf("0.00888"), mp.mpf("0.0089") * mp.cos(mp.mpf("0.3"))
    ALPHA = mp.pi / 2 + mp.mpf("0.3")
    C_SP = mp.log(U_STAR / R1) / ALPHA
    ZC = mp.mpf("0.0095") * mp.exp(1j * mp.mpf("0.6"))
    POLE = mp.mpf("1e-20")
KMAX = 12


def series_coeffs(J):
    """the inner formal series at the M = 1 zero (Theorem A), in mpmath: P, Q, C coefficients in z"""
    from series_arb import SeriesArb
    from flint import acb, arb, ctx
    ctx.prec = 256 + 4 * mp.mp.prec // 3
    A_STAR, WF_STAR = "2.5421480475", "0.7769940136"
    W0 = 2 * arb.pi() / arb("1.64389375")
    A = arb(A_STAR)
    Fh = {1: acb(0, -A / 2), -1: acb(0, A / 2)}
    sa = SeriesArb(Fh, acb(W0 * arb(WF_STAR)), M=1)
    d, s, g = sa.series(J)

    def cv(c):
        return mp.mpc(mp.mpf(c.real.mid().str(mp.mp.dps + 5, radius=False)), mp.mpf(c.imag.mid().str(mp.mp.dps + 5, radius=False)))
    D = [{m: cv(dj[m]) for m in ODD} for dj in d]
    S = [{m: cv(sj[m]) for m in ODD} for sj in s]
    G = [{k: cv(gj[k]) for k in EVEN} for gj in g]
    omega = 2 * mp.pi / mp.mpf("1.64389375") * mp.mpf(WF_STAR)
    return D, S, G, omega


class System:
    def __init__(self, lnn, J=60):
        self.D, self.S, self.G, self.w = series_coeffs(J)
        self.eps = mp.exp(-mp.mpf(lnn))
        self.mdl = BS.Model(self.w, self.eps, mp)
        self.J = J
        self.pole = (MUT == "pole")

    def series_state(self, z):
        N = min(self.J, max(8, int(0.5 / abs(z))))
        P = {m: sum(self.D[j][m] * z ** j for j in range(N)) for m in ODD}
        Q = {m: sum(self.S[j][m] * z ** j for j in range(N)) for m in ODD}
        C = {k: sum(self.G[j][k] * z ** j for j in range(N)) for k in EVEN}
        s = {m: 1j * m * self.w for m in ODD}
        CQ = BS.proj(C, Q, ODD)
        Phi = {m: CQ[m] - (1 + s[m]) * P[m] for m in ODD}
        return self.pack(P, Phi, C)

    @staticmethod
    def pack(P, Phi, C):
        return [P[m] for m in ODD] + [Phi[m] for m in ODD] + [C[k] for k in EVEN]

    @staticmethod
    def unpack(y):
        return dict(zip(ODD, y[:2])), dict(zip(ODD, y[2:4])), dict(zip(EVEN, y[4:]))

    def rates(self, z, y):
        P, Phi, C = self.unpack(y)
        e = self.eps
        E0 = {k: v / 2 for k, v in BS.proj(P, P, EVEN).items()}
        Q = self.mdl.Q_of(z, P, Phi, C, dict(E0))
        QQ = BS.proj(Q, Q, EVEN)
        PPh = BS.proj(P, Phi, EVEN)
        vt = {k: e * (-E0[k] + z * QQ[k] / 2 - PPh[k]) for k in EVEN}
        dP, dPhi, dC, _ = self.mdl.f_eps(z, P, Phi, C, vt)
        if self.pole:
            dPhi = {m: dPhi[m] + POLE / (z - ZC) for m in ODD}
        return self.pack(dP, dPhi, dC)


def gragg(f, s, y, H, n):
    h = mp.mpf(H) / n
    y0 = y
    y1 = [a + h * b for a, b in zip(y0, f(s, y0))]
    for i in range(1, n):
        d = f(s + i * h, y1)
        y0, y1 = y1, [a + 2 * h * b for a, b in zip(y0, d)]
    d = f(s + H, y1)
    return [(a + b + h * c) / 2 for a, b, c in zip(y0, y1, d)]


def bs_step(f, s, y, H, kmax=KMAX):
    T = []
    for k in range(kmax):
        row = [gragg(f, s, y, H, 2 * (k + 1))]
        for j in range(1, k + 1):
            fac = mp.mpf(2 * (k + 1)) ** 2 / mp.mpf(2 * (k + 1 - j)) ** 2 - 1
            row.append([a + (a - b) / fac for a, b in zip(row[j - 1], T[k - 1][j - 1])])
        T.append(row)
    return T[-1][-1], max(abs(a - b) for a, b in zip(T[-1][-1], T[-1][-2]))


# ---------------------------------------------------------------------------------------------------------------------
# legs: z(s), dz/ds on s in [0, 1]
# ---------------------------------------------------------------------------------------------------------------------
def make_leg(kind, **kw):
    """returns (zfun, dzfun)"""
    if kind == "ray":                                       # z = e^{i theta} / (Ua + (Ub - Ua) s), U linear in s
        e = mp.exp(1j * kw["theta"])
        Ua, Ub = 1 / kw["ra"], 1 / kw["rb"]
        return (lambda s: e / (Ua + (Ub - Ua) * s)), (lambda s: -e * (Ub - Ua) / (Ua + (Ub - Ua) * s) ** 2)
    if kind == "arc":                                       # |z| = r, theta from ta to tb
        r, ta, tb = kw["r"], kw["ta"], kw["tb"]
        return (lambda s: r * mp.exp(1j * (ta + (tb - ta) * s))), (lambda s: 1j * (tb - ta) * r * mp.exp(1j * (ta + (tb - ta) * s)))
    if kind == "spiral":                                    # |z| = u e^{-c theta}, theta from ta to tb
        u, c, ta, tb = kw["u"], kw["c"], kw["ta"], kw["tb"]
        lam = -c + 1j
        return (lambda s: u * mp.exp(lam * (ta + (tb - ta) * s))), (lambda s: lam * (tb - ta) * u * mp.exp(lam * (ta + (tb - ta) * s)))
    if kind == "real":
        ra, rb = kw["ra"], kw["rb"]
        Ua, Ub = 1 / ra, 1 / rb
        return (lambda s: 1 / (Ua + (Ub - Ua) * s)), (lambda s: -(Ub - Ua) / (Ua + (Ub - Ua) * s) ** 2)
    raise ValueError(kind)


def route(name):
    """the legs of a route from z_s = s0 e^{i alpha} to u*"""
    if name == "R1":
        return [("ray", dict(theta=ALPHA, ra=S0, rb=R1)), ("spiral", dict(u=U_STAR, c=C_SP, ta=ALPHA, tb=mp.mpf(0)))]
    if name == "R2":
        return [("arc", dict(r=S0, ta=ALPHA, tb=mp.mpf(0))), ("real", dict(ra=S0, rb=U_STAR))]
    if name == "R3":
        r1b = mp.mpf("0.0087")
        c3 = mp.log(U_STAR / r1b) / ALPHA
        return [("ray", dict(theta=ALPHA, ra=S0, rb=r1b)), ("spiral", dict(u=U_STAR, c=c3, ta=ALPHA, tb=mp.mpf(0)))]
    if name == "R4":
        t1 = mp.mpf("0.9")
        top = U_STAR * mp.exp(-C_SP * t1)
        return [("arc", dict(r=S0, ta=ALPHA, tb=t1)), ("ray", dict(theta=t1, ra=S0, rb=top)),
                ("spiral", dict(u=U_STAR, c=C_SP, ta=t1, tb=mp.mpf(0)))]
    if name == "R5":
        c5 = mp.mpf("0.5")
        ts = mp.log(U_STAR / S0) / c5
        return [("arc", dict(r=S0, ta=ALPHA, tb=ts)), ("spiral", dict(u=U_STAR, c=c5, ta=ts, tb=mp.mpf(0)))]
    raise ValueError(name)


def nsteps(zf, hu):
    """steps of |Delta U| <= hu along s in [0, 1] (U = 1/z, sampled)"""
    tot, prev = 0.0, 1 / zf(mp.mpf(0))
    for i in range(1, 401):
        cur = 1 / zf(mp.mpf(i) / 400)
        tot += float(abs(cur - prev))
        prev = cur
    return max(2, int(math.ceil(tot / hu)))


def start_data(sysm):
    zs = S0 * mp.exp(1j * ALPHA)
    y = sysm.series_state(zs)
    amp = mp.mpf(OPTS.get("amp", "1e-14"))
    # a deterministic admixture: amp times (1 + |y_i|) times a fixed unit complex number per component
    for i in range(len(y)):
        y[i] = y[i] + amp * (1 + abs(y[i])) * mp.exp(1j * mp.mpf(1 + 2 * i))
    return zs, y


def cmd_run():
    name = OPTS["route"]
    lnn = float(OPTS.get("n", "70"))
    hu = float(OPTS.get("hu", "0.25"))
    sysm = System(lnn)
    zs, y = start_data(sysm)
    if MUT == "data" and name == "R2":
        y = [v * (1 + mp.mpf("1e-25")) for v in y]
    t0 = time.time()
    worst_local, nrhs, trace = mp.mpf(0), 0, []
    for kind, kw in route(name):
        zf, dzf = make_leg(kind, **kw)
        nst = nsteps(zf, hu)

        def f(s, yy):
            return [v * dzf(s) for v in sysm.rates(zf(s), yy)]
        H = mp.mpf(1) / nst
        for i in range(nst):
            y, err = bs_step(f, mp.mpf(i) * H, y, H)
            worst_local = max(worst_local, err)
            if i % max(1, nst // 8) == 0:
                trace.append((kind, i, nst, float(abs(zf(mp.mpf(i + 1) * H))), float(max(abs(v) for v in y))))
        print(f"{name} {kind}: {nst} steps, end |z| = {float(abs(zf(mp.mpf(1)))):.6f}, worst local error estimate {mp.nstr(worst_local, 3)} "
              f"[{time.time() - t0:.0f} s]", flush=True)
    zend = zf(mp.mpf(1))
    yin = sysm.series_state(zend)
    res = dict(route=name, lnn=lnn, amp=OPTS.get("amp", "1e-14"), dps=mp.mp.dps, hu=hu, mutate=MUT, zend=[str(zend.real), str(zend.imag)],
               y=[[str(v.real), str(v.imag)] for v in y], worst_local=str(worst_local), seconds=time.time() - t0,
               w_over_inner=[float(abs(a - b)) for a, b in zip(y, yin)], trace=trace)
    out = os.path.join(OPTS["out"], f"{name}{'_' + MUT if MUT else ''}{'_' + OPTS['tag'] if 'tag' in OPTS else ''}.json")
    json.dump(res, open(out, "w"), indent=1)
    print("wrote", out)
    return 0


def cmd_compare():
    d = OPTS["out"]
    suf = (f"_{MUT}" if MUT else "") + (f"_{OPTS['tag']}" if "tag" in OPTS else "")
    def fn(n):                                  # --mutate=data: only R2 is rerun with the changed data
        return f"{n}_data.json" if (MUT == "data" and n == "R2") else f"{n}{suf if MUT != 'data' else ''}.json"
    names = [n for n in ("R1", "R2", "R3", "R4", "R5") if os.path.exists(os.path.join(d, fn(n)))]
    res = {n: json.load(open(os.path.join(d, fn(n)))) for n in names}
    ys = {n: [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in r["y"]] for n, r in res.items()}
    scale = max(abs(v) for v in ys[names[0]])
    tol = mp.mpf(OPTS.get("tol", "1e-30"))
    worst, pairs = mp.mpf(0), {}
    print(f"routes {names}; |Y(u*)| <= {mp.nstr(scale, 4)}; tolerance {OPTS.get('tol', '1e-30')} (relative)")
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            dd = max(abs(p - q) for p, q in zip(ys[a], ys[b])) / scale
            worst = max(worst, dd)
            pairs[f"{a}-{b}"] = float(dd)
            print(f"  {a} - {b}: max |difference| / max|Y| = {mp.nstr(dd, 3)}")
    for n in names:
        print(f"  {n}: |Y(u*) - inner series| = {mp.nstr(max(res[n]['w_over_inner']), 3)}, local error estimate {res[n]['worst_local'][:8]}")
    ok = len(names) >= 2 and worst <= tol
    print("agree" if ok else "DISAGREE", mp.nstr(worst, 3))
    if "json" in OPTS:
        json.dump(dict(routes=names, mutate=MUT, tol=OPTS.get("tol", "1e-30"), max_difference=float(worst), pairs=pairs, scale=float(scale),
                       lnn=res[names[0]]["lnn"], amp=res[names[0]]["amp"], dps=res[names[0]]["dps"], hu=res[names[0]]["hu"],
                       worst_local={n: res[n]["worst_local"][:8] for n in names},
                       seconds={n: res[n]["seconds"] for n in names}, agree=bool(ok)), open(OPTS["json"], "w"), indent=1)
    return 0 if ok else 1


def cmd_selftest():
    # (1) the integrator on y' = lambda y (known answer)
    lam = mp.mpc("0.5", "0.3")
    y, err = bs_step(lambda s, yy: [lam * yy[0]], mp.mpf(0), [mp.mpc(1)], mp.mpf("0.5"))
    e1 = abs(y[0] - mp.exp(lam / 2))
    print("scalar step error", mp.nstr(e1, 3))
    ok = e1 < mp.mpf("1e-35")
    return 0 if ok else 1


if __name__ == "__main__":
    mp.mp.dps = DPS
    sys.exit({"run": cmd_run, "compare": cmd_compare, "selftest": cmd_selftest}[CMD]())
