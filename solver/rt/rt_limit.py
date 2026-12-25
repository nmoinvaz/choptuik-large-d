"""The limit D -> 3 of the first solution in Reiterer and Trubowitz's variables (#1195, #1328); notes/LOW_D_LIMIT.md.

    python3 solver/rt/rt_limit.py eqs [--mutate=r2|split|wave|cone|constraint]        symbolic check of the D = 3 system
    python3 solver/rt/rt_limit.py fields STATES... [-o CSV]                            per-field scalings of the .rts states
    python3 solver/rt/rt_limit.py laws CSV [-o CSV] [--mutate=...]                     power laws fitted below D 3.04, held-out misses
    python3 solver/rt/rt_limit.py delta [-o CSV] [--mutate=...]                        expansions of Delta(D), planted first
    python3 solver/rt/rt_limit.py graph [-o SVG]                                       Delta and its slope against D

eqs. The system of rt_shoot_eqs_check.py (unknowns w, s_i, d_i, i = 2, 3, 4; n2 = D - 2, n3 = D - 3) with n3 = 0, n2 = 1 written
out by hand below, and checked against EEG's Omega_i^+- (rt_horizon.Omegas, itself checked against the covariant equations by
rt_eqs_check.py) at D = 3: the remainders must vanish identically. It also checks that the six (s, d) equations do not contain
w, that Omega_2^+- at D = 3 is the wave equation of the area radius R (so R = F(u+) + G(u-)), and the condition at the light
cone. Exit 1 when a remainder is not zero. The mutations break one entry each and must make it exit 1.
"""
import os
import sys
import csv
import math
import argparse
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
NAMES = ["w", "s2", "d2", "s3", "d3", "s4", "d4"]


# ---------------------------------------------------------------------------------------------------- symbolic
def system(D, mut=None):
    """The right sides of the xi-system and the constraint, for D symbolic or a number: dict of expressions.

    D = 3 is written out by hand (the branch `hand`); the general one is rt_shoot_eqs_check.py's."""
    import rt_horizon as rh
    X, mu = rh.X, rh.mu
    f = {}
    for nm in NAMES:
        f[nm], f[nm + "t"], f[nm + "x"] = sp.symbols(f"{nm} {nm}t {nm}x")
    w, s2, d2, s3, d3, s4, d4 = (f[k] for k in NAMES)
    k = lambda name: sp.Rational(1001, 1000) if mut == name else 1
    if D == "hand":
        R1 = -4 * w * s2 + 4 * (s3 * w + d3 * d2) - 2 * (s4**2 + d4**2) * k("r1")
        R2 = (d2**2 - s2**2) * k("r2")
        R3 = (d4**2 - s4**2) / 2
        R4 = s4 * s2 - d4 * d2
        T = {2: 2 * s2 + X * R2 / (2 * mu), 3: X * R3 / (2 * mu), 4: s4 - X * R4 / (2 * mu)}
        if mut == "split":
            T[3] = T[3] - w / 1000
        der = {w: (-w - X * R1 / (8 * mu)) / X}
        C = f["wt"] - X * R1 / 8 + (d3 * w + s3 * d2 - w * d2 - s4 * d4) / 2 * k("constraint")
    else:
        n2, n3 = D - 2, D - 3
        R1 = 2 * n3 * (w**2 + d2**2) - 4 * n2 * w * s2 + 4 * (s3 * w + d3 * d2) - 2 * (s4**2 + d4**2)
        R2 = n3 * (w**2 - 2 * w * s2) - s2**2 + n2 * d2**2
        R3 = n3 * (s2 * w - w**2 / 2 - d2**2 / 2) - (s4**2 - d4**2) / 2
        R4 = s4 * s2 - d4 * d2
        T = {2: 2 * n3 * w + 2 * s2 + X * R2 / (2 * mu), 3: -n3 * n2 * w + n2 * X * R3 / (2 * mu), 4: n2 * s4 - n2 * X * R4 / (2 * mu)}
        der = {w: (-n2 * w - X * R1 / (8 * mu)) / X}
        C = f["wt"] + (w - n2 * w) * mu - X * R1 / 8 + (d3 * w + s3 * d2 - w * d2 - s4 * d4) / 2
    for i in (2, 3, 4):
        s, d = f[f"s{i}"], f[f"d{i}"]
        Ls, Ld = s + f[f"s{i}t"] / mu, d + f[f"d{i}t"] / mu
        der[s] = (X**2 * Ls + X * Ld - T[i]) / (X * (1 - X**2))
        der[d] = s + X * der[s] + f[f"s{i}t"] / mu
    return f, der, C


def run_eqs():
    import rt_horizon as rh
    X, mu, t = rh.X, rh.mu, rh.t
    bad = [0]

    def report(name, e, expect_zero=True):
        z = sp.simplify(sp.expand(sp.together(e)))
        ok = (z == 0) == expect_zero
        bad[0] += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {name}" + ("" if z == 0 else f": remainder {str(z)[:110]}"), flush=True)

    f, der, C = system("hand", MUT)
    fg, derg, Cg = system(sp.Symbol("D"))
    # 1. Omega_i^+- at D = 3 against the hand system
    om = {(i, sg): (f[f"s{i}"] + sg * f[f"d{i}"]) / 2 for i in (2, 3, 4) for sg in (1, -1)}
    wx = sp.Symbol("wx")

    def Dop(sg, e):
        out = 0
        for nm in NAMES:
            c = sp.diff(e, f[nm])
            out += c * (sg * f[nm + "t"] + mu * (1 + sg * X) * (wx if nm == "w" else der[f[nm]]))
        return out

    Om = {sg: rh.Omegas(sg, f["w"], {1: om[2, 1], -1: om[2, -1]}, {1: om[3, 1], -1: om[3, -1]}, {1: om[4, 1], -1: om[4, -1]}, Dop, 3)
          for sg in (1, -1)}
    for i in (2, 3, 4):
        for sg in (1, -1):
            report(f"Omega_{i}^{'+' if sg > 0 else '-'} at D = 3", Om[sg][i - 1])
    s_ = Om[1][0] + Om[-1][0]
    d_ = Om[1][0] - Om[-1][0]
    nowt, rest = (s_, d_) if sp.expand(sp.diff(s_, f["wt"])) == 0 else (d_, s_)
    report("Omega_1 without w_t at D = 3", sp.expand(nowt).subs(wx, der[f["w"]]))
    report("the constraint at D = 3, Omega_1's other part", sp.expand(rest).subs(wx, der[f["w"]]) - 2 * X * C)
    # 2. the hand system is the general one at D = 3
    for nm in ("s2", "d2", "s3", "d3", "s4", "d4", "w"):
        report(f"general d{nm}/dxi at D = 3 equals the hand system", sp.simplify(derg[fg[nm]].subs(sp.Symbol("D"), 3) - der[f[nm]]).subs({fg[k]: f[k] for k in fg}))
    report("general constraint at D = 3 equals the hand one", (Cg.subs(sp.Symbol("D"), 3) - C).subs({fg[k]: f[k] for k in fg}))
    # 3. the split: no w in the six equations at D = 3, and w in them at general D
    for nm in ("s2", "d2", "s3", "d3", "s4", "d4"):
        report(f"d(d{nm}/dxi)/dw = 0 at D = 3", sp.diff(der[f[nm]], f["w"]))
    report("d(ds2/dxi)/dw is not zero at general D (control of the split)", sp.diff(derg[fg["s2"]], fg["w"]), expect_zero=False)
    # 4. Omega_2^+- at D = 3 is the wave equation of the area radius R: R = F(u+) + G(u-)
    R = sp.Function("R")(t, X)
    Dp = lambda e: sp.diff(e, t) + mu * (1 + X) * sp.diff(e, X)
    Dm = lambda e: -sp.diff(e, t) + mu * (1 - X) * sp.diff(e, X)
    w2 = {1: mu / X - Dp(R) / R, -1: mu / X - Dm(R) / R}
    k = sp.Rational(1001, 1000) if MUT == "wave" else 1
    Pn = {1: lambda e: Dp(e), -1: lambda e: Dm(e)}
    zero = sp.Symbol("zero")
    for sg, nm in ((1, "+"), (-1, "-")):
        O = rh.Omegas(sg, zero, {1: w2[1], -1: w2[-1]}, {1: zero, -1: zero}, {1: zero, -1: zero},
                      lambda s, e: Pn[s](e), 3)[1]
        D1 = Dm(R) if sg == 1 else Dp(R)
        wv = (Dp(Dm(R)) if sg == 1 else Dm(Dp(R))) + sg * mu * D1
        report(f"Omega_2^{nm} at D = 3 equals -xi (D^{nm} D^{'-' if sg > 0 else '+'} R + {'' if sg > 0 else '-'}mu D^{'-' if sg > 0 else '+'} R)/R", O + X * wv * k / R)
    ep, em = -(1 + X) * sp.exp(-mu * t), -(1 - X) * sp.exp(-mu * t)
    e2 = sp.exp(-mu * t)
    kk = sp.Rational(1001, 1000) if MUT == "wave" else 1
    for nm, e, want in (("D+ u+ = 0", Dp(ep), 0), ("D- u- = 0", Dm(em), 0), ("D+ u- = 2 mu e^(-mu t)", Dp(em), 2 * mu * e2 * kk),
                        ("D- u+ = -2 mu e^(-mu t)", Dm(ep), -2 * mu * e2)):
        report(nm, e - want)
    Ff, Gf = sp.Function("F"), sp.Function("G")
    Rs = Ff(ep) + Gf(em)
    report("R = F(u+) + G(u-) solves D+ D- R + mu D- R = 0", (Dp(Dm(Rs)) + mu * Dm(Rs)).doit())
    report("control: R = F(u+) G(u-) does not", (Dp(Dm(Ff(ep) * Gf(em))) + mu * Dm(Ff(ep) * Gf(em))).doit(), expect_zero=False)
    # 5. the light cone, xi = 1: Omega_2^- has no xi-derivative there; at D = 3 it is p_t = m (mu - p)
    p, m, pt = sp.symbols("p m pt")
    Dc = lambda s, e: -pt if e == p else 0
    O2 = rh.Omegas(-1, zero, {1: p, -1: m}, {1: zero, -1: zero}, {1: zero, -1: zero}, Dc, 3)[1].subs(X, 1)
    kc = sp.Rational(1001, 1000) if MUT == "cone" else 1
    report("Omega_2^- at xi = 1, D = 3: -p_t + m (mu - p)", O2 - (-pt + m * (mu - p * kc)))
    # 6. the rescaled limit: D = 3 + eps^2, w = W / eps. Every right side is a polynomial in eps with no negative power
    #    (eps * dw/dxi and eps * C too), so the limit exists with W^2 = lim n3 w^2 as a new source. Control: w = W / eps^2 does not.
    eps, W = sp.symbols("eps W", positive=True)
    pw = 2 if MUT == "scale" else 1
    sub = {fg["w"]: W / eps**pw, fg["wt"]: sp.Symbol("Wt") / eps**pw, sp.Symbol("D"): 3 + eps**2}
    lim = {}
    for nm in ("s2", "d2", "s3", "d3", "s4", "d4"):
        e = sp.together(derg[fg[nm]].subs(sub))
        lim[nm] = sp.limit(e, eps, 0) if not sp.limit(e, eps, 0).has(sp.oo, -sp.oo, sp.zoo) else None
        report(f"d{nm}/dxi is regular at eps = 0 with w = W/eps" + ("" if lim[nm] is not None else " (diverges)"), 0 if lim[nm] is not None else 1)
    for nm, e in (("eps dw/dxi", eps * derg[fg["w"]].subs(sub)), ("eps C", eps * Cg.subs(sub))):
        v = sp.limit(sp.together(e), eps, 0)
        report(f"{nm} is regular at eps = 0" + ("" if not v.has(sp.oo, -sp.oo, sp.zoo) else " (diverges)"), 1 if v.has(sp.oo, -sp.oo, sp.zoo) else 0)
        if not v.has(sp.oo, -sp.oo, sp.zoo):
            print("    limit:", sp.simplify(v))
    for nm in ("s2", "d2", "s3"):
        if lim[nm] is not None:
            print(f"    d{nm}/dxi at eps = 0:", sp.simplify(lim[nm]))
    print("exit", 1 if bad[0] else 0)
    return 1 if bad[0] else 0


# ---------------------------------------------------------------------------------------------------- states
STATE_DIR_HELP = "the .rts files of ~/in1195 (rt_shoot.py reads them)"
HALF = {"s4", "d4"}


def spectrum(f, half):
    """Fourier coefficients c_k of a periodic (or antiperiodic, half = True) series on M points; k = 0, 1, ... (k + 1/2)."""
    M = len(f)
    tg = 2 * np.pi * np.arange(M) / M
    G = np.fft.fft(f * np.exp(-0.5j * tg) if half else f.astype(complex)) / M
    k = np.fft.fftfreq(M, 1.0 / M) + (0.5 if half else 0.0)
    order = np.argsort(np.abs(k))
    return k[order], G[order]


def load_state(path):
    """A state of rtshoot as dict(D, M, mu, Delta, xi: [...], f: {name: {xi: series}}, hz: p, m, om3m, om4m, w1).

    Fields at xi = 0: only d_i (w and s_i vanish); at xi = 1: omega_2^+ = p, omega_2^- = m, omega_3^-, omega_4^- and the
    root w(1) of rtshoot's cone_w; at the nodes all seven."""
    import rt_shoot as rs
    h, zz = rs.read(path)
    z = zz[0]
    M, xs = h["M"], list(h["nodes"])
    P = lambda i: z[i * M:(i + 1) * M]
    f = {nm: {} for nm in NAMES}
    for j, nm in enumerate(("d2", "d3", "d4")):
        f[nm][0.0] = P(j)
    o = 3
    for x in xs:
        for nm in NAMES:
            f[nm][x] = P(o)
            o += 1
    p, m, o3m, o4m = P(o), P(o + 1), P(o + 2), P(o + 3)
    mu = float(z[(o + 4) * M])
    assert (o + 4) * M + 1 == len(z)
    D = h["D"]
    n3, n2 = D - 3.0, D - 2.0
    k = np.fft.fftfreq(M, 1.0 / M)
    pt = np.fft.ifft(1j * k * np.fft.fft(p)).real
    s, d = p + m, p - m
    hh = 2 * mu - s
    c = 4 * (mu * m - pt) + n2 * d * d - s * s
    w1 = np.sqrt(hh * hh - c / n3) - hh
    Delta = 4 * np.pi * mu + 2 * np.pi * P(1).mean()
    return dict(D=D, M=M, mu=mu, Delta=Delta, xs=[0.0] + xs + [1.0], nodes=xs, f=f, p=p, m=m, o3m=o3m, o4m=o4m, w1=w1, c=c, pt=pt)


def physical_B(st):
    """B = |grad R|^2 = (mu - xi w2+)(mu - xi w2-)/(mu + xi (w - s2)/2)^2 from the frame fields, at the nodes and at xi = 1."""
    mu, out = st["mu"], {0.0: np.ones(st["M"])}
    for x in st["nodes"]:
        w, s2, d2 = st["f"]["w"][x], st["f"]["s2"][x], st["f"]["d2"][x]
        pp, mm = (s2 + d2) / 2, (s2 - d2) / 2
        out[x] = (mu - x * pp) * (mu - x * mm) / (mu + x * (w - s2) / 2) ** 2
    p, m = st["p"], st["m"]
    out[1.0] = (mu - p) * (mu - m) / (mu + (st["w1"] - p - m) / 2) ** 2
    return out


def station_series(st):
    """name -> {xi: series} for every field the states hold, plus the physical B and the horizon's omega's."""
    S = {nm: dict(v) for nm, v in st["f"].items()}
    S["w"][1.0] = st["w1"]
    S["s2"][1.0], S["d2"][1.0] = st["p"] + st["m"], st["p"] - st["m"]
    S["om3m"] = {1.0: st["o3m"]}
    S["om4m"] = {1.0: st["o4m"]}
    S["B"] = physical_B(st)
    return S


def beta_fit(f, half, lo=4, hi=16):
    """Decay rate beta of |c_k| ~ e^{-beta k}: least squares of ln|c_k| on k over k in [lo, hi] (a measured slope of this
    window, not an error-free exponent); nan when the window is under 1e-14 of the largest coefficient."""
    k, G = spectrum(f, half)
    if half:
        sel = [i for i in range(len(k)) if lo <= abs(k[i]) <= hi and k[i] > 0]
    else:
        sel = [i for i in range(len(k)) if lo <= k[i] <= hi]
    a = np.abs(G[sel])
    if len(sel) < 4 or a.min() < 1e-14 * np.abs(G).max():
        return float("nan")
    return float(-np.polyfit(k[sel], np.log(a), 1)[0])


FIELD_ROWS = ["D", "M", "field", "xi", "sup", "t_at_sup", "mean", "l1", "h1", "beta"]


def run_fields(paths, out):
    rows = []
    for pth in paths:
        st = load_state(pth)
        S = station_series(st)
        for nm, per in S.items():
            half = nm in HALF or nm == "om4m"
            for x, ser in sorted(per.items()):
                i = int(np.argmax(np.abs(ser)))
                k, G = spectrum(ser, half)
                mean = float(ser.mean()) if not half else float("nan")
                rows.append(dict(D=repr(st["D"]), M=st["M"], field=nm, xi=x, sup=float(np.abs(ser).max()), t_at_sup=2 * np.pi * i / st["M"],
                                 mean=mean, l1=float(np.abs(ser).mean()), h1=float(abs(G[1]) if len(G) > 1 else 0.0),
                                 beta=beta_fit(ser, half)))
        rows.append(dict(D=repr(st["D"]), M=st["M"], field="mu", xi=float("nan"), sup=st["mu"], t_at_sup=float("nan"), mean=st["mu"], l1=st["mu"], h1=float("nan"), beta=float("nan")))
        rows.append(dict(D=repr(st["D"]), M=st["M"], field="Delta", xi=float("nan"), sup=st["Delta"], t_at_sup=float("nan"), mean=st["Delta"], l1=st["Delta"], h1=float("nan"), beta=float("nan")))
        rows.append(dict(D=repr(st["D"]), M=st["M"], field="c1", xi=1.0, sup=float(np.abs(st["c"]).max()), t_at_sup=float("nan"), mean=float(st["c"].mean()), l1=float(np.abs(st["c"]).mean()), h1=float("nan"), beta=float("nan")))
    with open(out, "w", newline="") as fo:
        wr = csv.DictWriter(fo, FIELD_ROWS)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.10g}" if isinstance(v, float) else v) for k, v in r.items()})
    print(f"wrote {len(rows)} rows to {out}")


# ---------------------------------------------------------------------------------------------------- laws
HELD = [3.003, 3.0035]
FIT_HI = 0.0201          # the fit window is n3 = D - 3 in [0.004, 0.02]: eleven states


def law_fit(kind, n3, y):
    """Fit one law to (n3, y); returns (predict, params dict). Pure powers are fitted in logs, the rest by least squares in y."""
    n3, y = np.asarray(n3, float), np.asarray(y, float)
    s = np.sqrt(n3)
    if kind == "pow":
        sg = 1.0 if y.mean() >= 0 else -1.0
        if np.any(sg * y <= 0):
            return None, {}
        p, lna = np.polyfit(np.log(n3), np.log(sg * y), 1)
        return (lambda x: sg * np.exp(lna) * np.asarray(x, float) ** p), dict(p=p, a=sg * np.exp(lna))
    if kind in ("spoly", "npoly"):
        t = s if kind == "spoly" else n3
        A = np.vander(t, 3, increasing=True)
        c = np.linalg.lstsq(A, y, rcond=None)[0]
        base = (lambda x: np.sqrt(np.asarray(x, float))) if kind == "spoly" else (lambda x: np.asarray(x, float))
        return (lambda x: np.vander(base(x), 3, increasing=True) @ c), dict(c0=c[0], c1=c[1], c2=c[2])
    if kind == "cpow":
        best = None
        for p in np.arange(-1.5, 1.5001, 0.005):
            if abs(p) < 0.02:
                continue
            A = np.stack([np.ones_like(n3), n3**p], 1)
            c, res, *_ = np.linalg.lstsq(A, y, rcond=None)
            r = float(np.sum((A @ c - y) ** 2))
            if best is None or r < best[0]:
                best = (r, p, c)
        _, p, c = best
        return (lambda x: c[0] + c[1] * np.asarray(x, float) ** p), dict(p=p, c0=c[0], a=c[1])
    raise ValueError(kind)


LAWS = ["pow", "cpow", "spoly", "npoly"]


def series_of(rows, field, xi, qty):
    out = {}
    for r in rows:
        if r["field"] == field and (r["xi"] == xi) and r["M"] == "96":
            out[float(r["D"])] = float(r[qty])
    return out


def run_laws(csvin, out, mutate=None):
    rows = list(csv.DictReader(open(csvin)))
    keys = sorted({(r["field"], r["xi"]) for r in rows})
    res = []
    for field, xi in keys:
        for qty in ("sup", "l1", "h1"):
            d = series_of(rows, field, xi, qty)
            if mutate == "heldin":
                pass
            Dfit = sorted(D for D in d if 0.003 < D - 3 < FIT_HI and D not in HELD)
            if len(Dfit) < 8 or any(D not in d for D in HELD) or not all(np.isfinite(list(d.values()))):
                continue
            n3 = np.array(Dfit) - 3
            y = np.array([d[D] for D in Dfit])
            if mutate == "heldin":
                Dfit_ = Dfit + HELD
                n3 = np.array(Dfit_) - 3
                y = np.array([d[D] for D in Dfit_])
            if np.abs(y).max() < 1e-12:
                continue
            for kind in LAWS:
                pred, par = law_fit(kind, n3, y)
                if pred is None:
                    continue
                rms = float(np.sqrt(np.mean((pred(n3) - y) ** 2)) / np.abs(y).max())
                miss = [float((pred([D - 3])[0] - d[D]) / abs(d[D])) for D in HELD]
                if mutate == "shift":
                    miss = [float((pred([D - 3])[0] * 1.0 - d[D] * 1.05) / abs(d[D])) for D in HELD]
                res.append(dict(field=field, xi=xi, qty=qty, law=kind, **{f"par_{k}": f"{v:.8g}" for k, v in par.items()},
                                fit_rms_rel=f"{rms:.3g}", miss_3p0035=f"{miss[0]:.3g}", miss_3p003=f"{miss[1]:.3g}"))
    cols = ["field", "xi", "qty", "law", "par_p", "par_a", "par_c0", "par_c1", "par_c2", "fit_rms_rel", "miss_3p0035", "miss_3p003"]
    with open(out, "w", newline="") as fo:
        wr = csv.DictWriter(fo, cols, extrasaction="ignore", restval="")
        wr.writeheader()
        wr.writerows(res)
    print(f"wrote {len(res)} rows to {out}")
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["eqs", "fields", "laws", "delta", "graph"])
    ap.add_argument("args", nargs="*")
    ap.add_argument("-o", dest="o")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    if a.cmd == "eqs":
        sys.exit(run_eqs())
    if a.cmd == "fields":
        run_fields(a.args, a.o)
    if a.cmd == "laws":
        run_laws(a.args[0], a.o, a.mutate)


if __name__ == "__main__":
    main()
