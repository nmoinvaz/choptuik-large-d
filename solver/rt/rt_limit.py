"""The limit D -> 3 of the first solution in Reiterer and Trubowitz's variables (#1195, #1328); notes/LOW_D_LIMIT.md.

    python3 solver/rt/rt_limit.py eqs [--mutate=r1|r2|split|wave|cone|constraint|scale]     symbolic check of the D = 3 system, exit 1 on a remainder
    python3 solver/rt/rt_limit.py fields STATES... -o solver/rt/data/rt_limit_fields.csv     per-field, per-xi scalings of .rts states (rt_shoot.py)
    python3 solver/rt/rt_limit.py laws solver/rt/data/rt_limit_fields.csv -o solver/rt/data/rt_limit_scalings.csv [--mutate=shift]
    python3 solver/rt/rt_limit.py delta -o solver/rt/data/rt_limit_delta.csv [--mutate=shift]   (also rt_limit_delta_L.csv)
    python3 solver/rt/rt_limit.py extrap --dir DIR -o solver/rt/data/rt_limit_extrap.csv [--mutate=dropW|constraint]
    python3 solver/rt/rt_limit.py ident --dir DIR [--mutate=sign]                                    Delta from B at the cone against the state's
    python3 solver/rt/rt_limit.py turn [--mutate=above]                                              the minimum of Delta near D 3.0011, from rt_values.csv
    python3 solver/rt/rt_limit.py summary                                                  the note's tables, from the CSVs
    python3 solver/rt/rt_limit.py graph -o solver/rt/rt_limit.svg                          Delta and its slope (hp/data_graphs.py)

The states are the .rts files of the walk to D 3.003 (rt_shoot.py reads them), not in this repository (raw output goes to the raw-data repository); `fields` takes their paths, and `extrap`
and `ident` take their folder as --dir DIR. Python 3 with numpy and sympy; no np.longdouble.

eqs. The system of rt_shoot_eqs_check.py (unknowns w, s_i, d_i, i = 2, 3, 4; n2 = D - 2, n3 = D - 3) with n3 = 0, n2 = 1 written out by
hand below, and checked against EEG's Omega_i^+- (rt_horizon.Omegas, itself checked against the covariant equations by rt_eqs_check.py)
at D = 3: the remainders must vanish identically. It also checks that the six (s, d) equations lose w, that Omega_2^+- at D = 3 is the
wave equation of the area radius R (so R = F(u+) + G(u-)), the condition at the light cone, and that with D = 3 + eps^2 and w = W / eps
every right side is regular at eps = 0. The mutations break one entry each and must make it exit 1.

laws, delta, extrap each run a planted check first (its truth known, same code path) and exit 1 when it fails; the mutations break it.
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
STATES_DIR = [None]


def state_path(name):
    if not STATES_DIR[0]:
        sys.exit("give the folder of the .rts states: --dir DIR")
    return os.path.join(STATES_DIR[0], name + ".rts")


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


def physical_B(st, mutate=None):
    """B = |grad R|^2 = (mu - xi w2+)(mu - xi w2-)/(mu + xi (w - s2)/2)^2 from the frame fields, at the nodes and at xi = 1."""
    mu, out = st["mu"], {0.0: np.ones(st["M"])}
    for x in st["nodes"]:
        w, s2, d2 = st["f"]["w"][x], st["f"]["s2"][x], st["f"]["d2"][x]
        pp, mm = (s2 + d2) / 2, (s2 - d2) / 2
        out[x] = (mu - x * pp) * (mu - x * mm) / (mu + x * (w - s2) / 2) ** 2
    p, m = st["p"], st["m"]
    sg = 1.0 if mutate == "sign" else -1.0
    out[1.0] = (mu - p) * (mu - m) / (mu + (st["w1"] + sg * (p + m)) / 2) ** 2
    return out


def station_series(st):
    """name -> {xi: series} for every field the states hold, plus the physical B and the horizon's omega's."""
    S = {nm: dict(v) for nm, v in st["f"].items()}
    S["w"][1.0] = st["w1"]
    S["s2"][1.0], S["d2"][1.0] = st["p"] + st["m"], st["p"] - st["m"]
    S["om3m"] = {1.0: st["o3m"]}
    S["om4m"] = {1.0: st["o4m"]}
    S["B"] = physical_B(st)
    eps = math.sqrt(st["D"] - 3.0)
    S["W"] = {x: eps * v for x, v in S["w"].items()}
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


FIELD_ROWS = ["D", "M", "field", "xi", "sup", "inf", "t_at_sup", "mean", "l1", "h1", "beta"]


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
                rows.append(dict(D=repr(st["D"]), M=st["M"], field=nm, xi=x, sup=float(np.abs(ser).max()), inf=float(np.abs(ser).min()), t_at_sup=2 * np.pi * i / st["M"],
                                 mean=mean, l1=float(np.abs(ser).mean()), h1=float(abs(G[1]) if len(G) > 1 else 0.0),
                                 beta=beta_fit(ser, half)))
        rows.append(dict(D=repr(st["D"]), M=st["M"], field="mu", xi=float("nan"), sup=st["mu"], t_at_sup=float("nan"), mean=st["mu"], l1=st["mu"], h1=float("nan"), beta=float("nan")))
        rows.append(dict(D=repr(st["D"]), M=st["M"], field="Delta", xi=float("nan"), sup=st["Delta"], t_at_sup=float("nan"), mean=st["Delta"], l1=st["Delta"], h1=float("nan"), beta=float("nan")))
        rows.append(dict(D=repr(st["D"]), M=st["M"], field="c1", xi=1.0, sup=float(np.abs(st["c"]).max()), t_at_sup=float("nan"), mean=float(st["c"].mean()), l1=float(np.abs(st["c"]).mean()), h1=float("nan"), beta=float("nan")))
    with open(out, "w", newline="") as fo:
        wr = csv.DictWriter(fo, FIELD_ROWS)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: ((f"{v:.5g}" if k == "beta" else f"{v:.10g}") if isinstance(v, float) else v) for k, v in r.items()})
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


def planted_laws(mutate=None):
    """Planted truth: q = 1.5 + 3 n3^(-1/2) on the states' D, through the same fit and held-out code; the pure power must miss, the shifted
    power must find p to 0.01 and miss the held rows by under 1e-9. --mutate=shift scales the held rows' truth by 1.05, so the check must fail."""
    Dall = sorted({float(r["D"]) for r in csv.DictReader(open(FIELDS_CSV)) if r["M"] == "96"})
    d = {D: 1.5 + 3.0 * (D - 3) ** -0.5 for D in Dall}
    if mutate == "shift":
        for D in HELD:
            d[D] *= 1.05
    Dfit = [D for D in Dall if 0.003 < D - 3 < FIT_HI and D not in HELD]
    pred, par = law_fit("cpow", np.array(Dfit) - 3, np.array([d[D] for D in Dfit]))
    miss = max(abs(pred([D - 3])[0] / d[D] - 1) for D in HELD)
    ok = abs(par["p"] + 0.5) < 0.01 and miss < 1e-9
    print(f"planted shifted power: p = {par['p']:.4f} (true -0.5), held-out miss {miss:.1e} -> {'ok' if ok else 'FAIL'}")
    return ok


def run_laws(csvin, out, mutate=None):
    if not planted_laws(mutate):
        sys.exit(1)
    rows = list(csv.DictReader(open(csvin)))
    keys = sorted({(r["field"], r["xi"]) for r in rows})
    res = []
    for field, xi in keys:
        for qty in ("sup", "l1", "h1"):
            d = series_of(rows, field, xi, qty)
            Dfit = sorted(D for D in d if 0.003 < D - 3 < FIT_HI and D not in HELD)
            if len(Dfit) < 8 or any(D not in d for D in HELD) or not all(np.isfinite(list(d.values()))):
                continue
            n3 = np.array(Dfit) - 3
            y = np.array([d[D] for D in Dfit])
            if np.abs(y).max() < 1e-12:
                continue
            for kind in LAWS:
                pred, par = law_fit(kind, n3, y)
                if pred is None:
                    continue
                rms = float(np.sqrt(np.mean((pred(n3) - y) ** 2)) / np.abs(y).max())
                miss = [float((pred([D - 3])[0] - d[D]) / abs(d[D])) for D in HELD]
                res.append(dict(field=field, xi=xi, qty=qty, law=kind, **{f"par_{k}": f"{v:.8g}" for k, v in par.items()},
                                fit_rms_rel=f"{rms:.3g}", miss_3p0035=f"{miss[0]:.3g}", miss_3p003=f"{miss[1]:.3g}"))
    cols = ["field", "xi", "qty", "law", "par_p", "par_a", "par_c0", "par_c1", "par_c2", "fit_rms_rel", "miss_3p0035", "miss_3p003"]
    with open(out, "w", newline="") as fo:
        wr = csv.DictWriter(fo, cols, extrasaction="ignore", restval="")
        wr.writeheader()
        wr.writerows(res)
    print(f"wrote {len(res)} rows to {out}")
    return res


# ---------------------------------------------------------------------------------------------------- Delta near 3
RT_VALUES = os.path.join(HERE, "data", "rt_values.csv")
FIELDS_CSV = os.path.join(HERE, "data", "rt_limit_fields.csv")
DELTA_HI = 0.0301        # the fits use D <= 3.03


def delta_table():
    """(D, Delta) of the first solution, D <= 3.03: rt_values.csv at its highest M per D, and the states' own Delta (the .rts
    files of the walk, rt_limit_fields.csv) for the D that rt_values.csv lacks (3.003, 3.0035, 3.004, 3.00484375)."""
    tab = {}
    for r in csv.DictReader(open(FIELDS_CSV)):
        if r["field"] == "Delta" and float(r["D"]) - 3 < DELTA_HI and r["M"] == "96":
            tab[float(r["D"])] = float(r["mean"])
    best = {}
    for r in csv.DictReader(open(RT_VALUES)):
        if r["solution"] == "1" and float(r["D"]) - 3 < DELTA_HI and float(r["D"]) > 3.0049:
            D, M = float(r["D"]), int(r["M"])
            if D not in best or M > best[D][0]:
                best[D] = (M, float(r["Delta"][:25]))
    for D, (M, v) in best.items():
        tab[D] = v
    return np.array(sorted(tab)), np.array([tab[D] for D in sorted(tab)])


def _design(kind, k, n3, p=None):
    e = np.sqrt(n3)
    if kind == "poly_n3":
        return np.vander(n3, k + 1, increasing=True)
    if kind == "poly_eps":
        return np.vander(e, k + 1, increasing=True)
    if kind == "poly_n3_pow":                       # k analytic terms (1, n3, ...) and a n3^p
        return np.column_stack([np.vander(n3, k, increasing=True), n3**p])
    if kind == "poly_n3_log":                       # k + 1 analytic terms and n3 ln n3
        return np.column_stack([np.vander(n3, k + 1, increasing=True), n3 * np.log(n3)])
    if kind == "power0":                            # c n3^p (1 + b n3 + ...): k extra terms; limit 0
        return np.column_stack([n3**p * n3**j for j in range(k + 1)])
    raise ValueError(kind)


FAMILIES = ([("poly_n3", k) for k in range(2, 7)] + [("poly_eps", k) for k in range(2, 7)] + [("poly_n3_pow", k) for k in (1, 2, 3)]
            + [("poly_n3_log", k) for k in (1, 2, 3)] + [("power0", k) for k in (0, 1, 2)])


def fit_family(kind, k, n3, y, at):
    """Least squares in y; kinds with a free exponent scan p. Returns (values at `at` (array of n3), p, rms)."""
    ps = [None]
    if kind == "poly_n3_pow":
        ps = list(np.arange(0.05, 0.96, 0.01))
        ps = [p for p in ps if abs(p - round(p)) > 0.03]
    if kind == "power0":
        ps = list(np.arange(0.02, 1.0, 0.01))
    best = None
    for p in ps:
        A = _design(kind, k, n3, p)
        c = np.linalg.lstsq(A, y, rcond=None)[0]
        r = float(np.sqrt(np.mean((A @ c - y) ** 2)))
        if best is None or r < best[0]:
            best = (r, p, c)
    r, p, c = best
    return _design(kind, k, np.asarray(at, float), p) @ c, p, r


def delta_fits(D, Y, held, at=(0.0,), mutate=None):
    """Every family fitted on the rows not in `held`, predicting the held rows and `at` (n3 values; 0 is D = 3)."""
    n3 = D - 3
    keep = np.array([not any(abs(d - h) < 1e-12 for h in held) for d in D])
    out = []
    for kind, k in FAMILIES:
        npar = k + 1 + (kind in ("poly_n3_pow", "poly_n3_log")) + (kind == "poly_n3_pow") * 0
        if kind == "poly_n3_pow":
            npar = k + 1
        if keep.sum() < npar + 4:
            continue
        at_all = np.concatenate([n3[~keep], np.asarray(at, float)])
        at_all_safe = np.where(at_all == 0, 1e-30, at_all)
        v, p, r = fit_family(kind, k, n3[keep], Y[keep], at_all_safe)
        nh = int((~keep).sum())
        v = np.array(v)
        if mutate == "shift":
            v[:nh] += 1e-3
        out.append(dict(kind=kind, k=k, p=p, rms=r, miss=np.abs(v[:nh] - Y[~keep]), pred=v[nh:]))
    return out


def retained(fits, factor=10.0):
    """The fits whose largest held-out miss is within `factor` of the best one's: what the bar is taken over."""
    m = np.array([f["miss"].max() for f in fits])
    return [f for f, mm in zip(fits, m) if mm <= factor * m.min()]


def planted_truths(D, Y):
    """Synthetic Delta(D) with a known limit, on the same D: the real values' own polynomial fits, and an Ecker power law."""
    n3 = D - 3
    T = {}
    c = np.linalg.lstsq(np.vander(n3, 4, increasing=True), Y, rcond=None)[0]
    T["analytic_n3"] = (lambda x: np.vander(np.atleast_1d(x), 4, increasing=True) @ c, c[0])
    e = np.sqrt(n3)
    c2 = np.linalg.lstsq(np.vander(e, 4, increasing=True), Y, rcond=None)[0]
    T["analytic_eps"] = (lambda x: np.vander(np.sqrt(np.atleast_1d(x)), 4, increasing=True) @ c2, c2[0])
    T["log"] = (lambda x: 1.9 + 14.0 * np.atleast_1d(x) + 60 * np.atleast_1d(x) * np.log(np.atleast_1d(x)) + 300 * np.atleast_1d(x) ** 2, 1.9)
    T["ecker_power"] = (lambda x: 3.88 * np.atleast_1d(x) ** 0.15, 0.0)
    c8 = np.linalg.lstsq(np.vander(e, 9, increasing=True), Y, rcond=None)[0]       # out of the families: degree 8 in eps
    T["outside_eps8"] = (lambda x: np.vander(np.sqrt(np.atleast_1d(x)), 9, increasing=True) @ c8, c8[0])
    T["outside_quarter"] = (lambda x: 1.80 + 1.2 * np.atleast_1d(x) ** 0.25 + 9.0 * np.atleast_1d(x) ** 0.5 + 40 * np.atleast_1d(x), 1.80)
    return T


def run_delta(out, mutate=None):
    D, Y = delta_table()
    held = [float(d) for d in D[:2]]
    print("table: D from", D[0], "to", D[-1], "n =", len(D), "held out", held)
    rows = []
    at = [0.0, 0.002, 0.001]
    fits = delta_fits(D, Y, held, at, mutate)
    ret = retained(fits)
    full = delta_fits(D, Y, [], at, mutate)          # on every row, for the quoted values
    key = {(f["kind"], f["k"]): f for f in full}
    for f in fits:
        g = key.get((f["kind"], f["k"]))
        rows.append(dict(set="real", truth="", kind=f["kind"], k=f["k"], p=f"{f['p']:.3g}" if f["p"] is not None else "", rms=f"{f['rms']:.3g}",
                         miss_3p003=f"{f['miss'][0]:.3g}", miss_3p0035=f"{f['miss'][1]:.3g}", retained=int(f in ret),
                         D3_heldout_fit=f"{f['pred'][0]:.8g}", D3_all=f"{g['pred'][0]:.8g}" if g else "", D3p002_all=f"{g['pred'][1]:.8g}" if g else "",
                         D3p001_all=f"{g['pred'][2]:.8g}" if g else ""))
    vals = np.array([key[(f["kind"], f["k"])]["pred"][0] for f in ret if (f["kind"], f["k"]) in key])
    v2 = np.array([key[(f["kind"], f["k"])]["pred"][1] for f in ret if (f["kind"], f["k"]) in key])
    v1 = np.array([key[(f["kind"], f["k"])]["pred"][2] for f in ret if (f["kind"], f["k"]) in key])
    print(f"retained {len(ret)} of {len(fits)}: " + ", ".join(f"{f['kind']}{f['k']}" for f in ret))
    for nm, v in (("Delta(3)", vals), ("Delta(3.002)", v2), ("Delta(3.001)", v1)):
        print(f"  {nm} = {v.mean():.5f}  range {v.min():.5f}..{v.max():.5f}  half-range {(v.max() - v.min()) / 2:.5f}  ({len(v)} fits)")
    # planted truths: same D, noise 1e-9
    rng = np.random.default_rng(1195)
    fail = 0
    for nm, (fn, lim) in planted_truths(D, Y).items():
        Yp = fn(D - 3) + 1e-9 * rng.standard_normal(len(D))
        fp = delta_fits(D, Yp, held, [0.0], mutate)
        rp = retained(fp)
        v = np.array([f["pred"][0] for f in rp])
        half = (v.max() - v.min()) / 2
        best = min(fp, key=lambda f: f["miss"].max())
        ok = abs(v.mean() - lim) <= max(half, 1e-3) * 1.5 if nm != "ecker_power" else abs(v.mean() - lim) <= 0.25
        if nm.startswith("outside"):          # not expected to be recovered: report how far off the bar is
            print(f"    (outside the families: miss/half-range = {abs(v.mean() - lim) / max(half, 1e-12):.1f})")
            ok = True
        fail += not ok
        print(f"  planted {nm}: true Delta(3) {lim:.4f}; retained {len(rp)}, mean {v.mean():.5f} range {v.min():.5f}..{v.max():.5f}; best family {best['kind']}{best['k']} (miss {best['miss'].max():.1e}) -> {'ok' if ok else 'FAIL'}")
        for f in rp:
            rows.append(dict(set="planted", truth=nm, kind=f["kind"], k=f["k"], p=f"{f['p']:.3g}" if f["p"] is not None else "", rms=f"{f['rms']:.3g}",
                             miss_3p003=f"{f['miss'][0]:.3g}", miss_3p0035=f"{f['miss'][1]:.3g}", retained=1, D3_heldout_fit=f"{f['pred'][0]:.8g}"))
    cols = ["set", "truth", "kind", "k", "p", "rms", "miss_3p003", "miss_3p0035", "retained", "D3_heldout_fit", "D3_all", "D3p002_all", "D3p001_all"]
    with open(out, "w", newline="") as fo:
        wr = csv.DictWriter(fo, cols, restval="")
        wr.writeheader()
        wr.writerows(rows)
    print("wrote", out)
    Lout = out.replace(".csv", "_L.csv")           # solver/rt/data/rt_limit_delta_L.csv: the local exponent (D - 3) dDelta/dD / Delta
    mid, sl = (D[1:] + D[:-1]) / 2, np.diff(Y) / np.diff(D)
    with open(Lout, "w", newline="") as fo:
        wr = csv.writer(fo)
        wr.writerow(["D_mid", "gap", "slope_dDelta_dD", "local_exponent"])
        for m_, g_, s_, y_ in zip(mid, np.diff(D), sl, (Y[1:] + Y[:-1]) / 2):
            wr.writerow([f"{m_:.8f}", f"{g_:.3g}", f"{s_:.5f}", f"{(m_ - 3) * s_ / y_:.5f}"])
    print("wrote", Lout)
    return 1 if fail else 0


# ---------------------------------------------------------------------------------------------------- the leading-order problem
EXTRAP_STATES = ["D3.003", "D3.0035", "D3.004", "D3.005", "D3.0075", "D3.01", "M96_D3.015", "M96_D3.02"]
PAIRS = [(0.2, 0.3), (0.3, 0.4), (0.4, 0.5), (0.5, 0.6), (0.6, 0.7)]


def dt_of(f, half):
    M = len(f)
    k = np.fft.fftfreq(M, 1.0 / M) + (0.5 if half else 0.0)
    tg = 2 * np.pi * np.arange(M) / M
    ph = np.exp(-0.5j * tg) if half else 1.0
    F = np.fft.fft(f * ph)
    return (np.fft.ifft(1j * k * F) / ph).real


def rhs(F, mu, X, n3, mode, W=None):
    """d/dxi of s2, d2, s3, d3, s4, d4 (and of w, or W in 'limit') at a node.
    full: the general system with this n3; D3: n3 = 0, n2 = 1 and no w; limit: n3 = 0 with n3 w^2 replaced by W^2 and n3 w by 0."""
    n2 = n3 + 1.0 if mode == "full" else 1.0
    s2, d2, s3, d3, s4, d4 = (F[k] for k in ("s2", "d2", "s3", "d3", "s4", "d4"))
    if mode == "full":
        w = F["w"]
        R2 = n3 * (w**2 - 2 * w * s2) - s2**2 + n2 * d2**2
        R3 = n3 * (s2 * w - w**2 / 2 - d2**2 / 2) - (s4**2 - d4**2) / 2
        t2, t3 = 2 * n3 * w + 2 * s2, -n3 * n2 * w
    else:
        W2 = 0.0 if mode == "D3" else W**2
        R2 = W2 - s2**2 + d2**2
        R3 = -W2 / 2 - (s4**2 - d4**2) / 2
        t2, t3 = 2 * s2, 0.0
    R4 = s4 * s2 - d4 * d2
    T = {2: t2 + X * R2 / (2 * mu), 3: t3 + n2 * X * R3 / (2 * mu), 4: n2 * s4 - n2 * X * R4 / (2 * mu)}
    out = {}
    for i in (2, 3, 4):
        half = i == 4
        s, d = F[f"s{i}"], F[f"d{i}"]
        st, dtt = dt_of(s, half), dt_of(d, half)
        ds = (X**2 * (s + st / mu) + X * (d + dtt / mu) - T[i]) / (X * (1 - X**2))
        out[f"s{i}"] = ds
        out[f"d{i}"] = s + X * ds + st / mu
    if mode == "full":
        w = F["w"]
        R1 = 2 * n3 * (w**2 + d2**2) - 4 * n2 * w * s2 + 4 * (s3 * w + d3 * d2) - 2 * (s4**2 + d4**2)
        out["w"] = (-n2 * w - X * R1 / (8 * mu)) / X
    elif mode == "limit":
        out["W"] = W * (-1 / X - (s3 - s2) / (2 * mu))
    return out


def trapezoid_misfit(A, B, xa, xb, n3, mode, mu):
    """Per field: max_t |f_b - f_a - h/2 (f'_a + f'_b)| / max_t (|f_b - f_a| + h/2 (|f'_a| + |f'_b|)). The trapezoid rule's own error is
    about h^3 f'''/12; the 'full' mode on a solved state measures it."""
    h = xb - xa
    ra, rb = rhs(A, mu, xa, n3, mode, A.get("W")), rhs(B, mu, xb, n3, mode, B.get("W"))
    out = {}
    for k in ra:
        e = np.abs(B[k] - A[k] - h / 2 * (ra[k] + rb[k])).max()
        sc = (np.abs(B[k] - A[k]) + h / 2 * (np.abs(ra[k]) + np.abs(rb[k]))).max()
        out[k] = e / sc
    return out


def node_fields(st, x):
    F = {nm: st["f"][nm][x] for nm in NAMES}
    F["W"] = math.sqrt(st["D"] - 3) * F["w"]
    return F


def extrapolate_state(sts, order, var):
    """The polynomial of `order` in var (n3 or eps) through the first order + 1 states of sts, at var = 0: the fields at the
    nodes, mu, the horizon's c and W(1) = eps w(1)."""
    use = sts[:order + 1]
    v = np.array([(s["D"] - 3) if var == "n3" else math.sqrt(s["D"] - 3) for s in use])
    V = np.vander(v, order + 1, increasing=True)
    inv0 = np.linalg.solve(V.T, np.eye(order + 1)[0])
    comb = lambda ys: sum(wj * y for wj, y in zip(inv0, ys))
    nodes = {x: {nm: comb([node_fields(s, x)[nm] for s in use]) for nm in NAMES + ["W"]} for x in use[0]["nodes"]}
    return nodes, float(comb([s["mu"] for s in use])), comb([s["c"] for s in use]), comb([math.sqrt(s["D"] - 3) * s["w1"] for s in use])


def lead_constraint(F, x):
    """The part of the constraint at order 1/eps with w = W/eps: W_t = W (xi (s3 - s2) / 2 - (d3 - d2) / 2), as the residual over the
    sum of the terms' sizes, max over t."""
    Wt = dt_of(F["W"], False)
    a = F["W"] * x * (F["s3"] - F["s2"]) / 2
    b = F["W"] * (F["d3"] - F["d2"]) / 2
    return float(np.abs(Wt - a + b).max() / (np.abs(Wt) + np.abs(a) + np.abs(b)).max())


def planted_extrap(mutate=None):
    """Planted truth for lead_constraint: s2 = s3 = 0, d2 = 0, d3 = -2 c cos t, so W_t = W (xi (s3 - s2)/2 - (d3 - d2)/2) = c cos t W has the
    periodic solution W = exp(c sin t). The residual must be under 1e-9; --mutate=dropW perturbs W and it must not be."""
    t = 2 * np.pi * np.arange(96) / 96
    c = 1.3
    z = np.zeros(96)
    F = dict(W=np.exp(c * np.sin(t)), s2=z, s3=z, d2=z, d3=-2 * c * np.cos(t))
    if mutate == "dropW":
        F["W"] = F["W"] + 0.3 * np.sin(np.arange(96))
    r = lead_constraint(F, 0.5)
    print(f"planted W = exp(c sin t): leading constraint residual {r:.1e} -> {'ok' if r < 1e-9 else 'FAIL'}")
    return r < 1e-9


def full_constraint(st, x, n3, mutate=None):
    n2 = n3 + 1
    F = {k: st["f"][k][x] for k in NAMES}
    w, s2, d2, s3, d3, s4, d4 = (F[k] for k in NAMES)
    R1 = 2 * n3 * (w**2 + d2**2) - 4 * n2 * w * s2 + 4 * (s3 * w + d3 * d2) - 2 * (s4**2 + d4**2)
    sg = -1.0 if mutate == "constraint" else 1.0
    C = dt_of(w, False) + (w - n2 * w) * st["mu"] - x * R1 / 8 + sg * (d3 * w + s3 * d2 - w * d2 - s4 * d4) / 2
    sc = max(np.abs(dt_of(w, False)).max(), np.abs(x * R1 / 8).max(), np.abs((d3 * w + s3 * d2 - w * d2 - s4 * d4) / 2).max())
    return float(np.abs(C).max() / sc)


def run_extrap(out, mutate=None):
    ok = planted_extrap(mutate)
    sts = [load_state(state_path(n)) for n in EXTRAP_STATES]
    rows = []
    for st in sts:
        worst = max(full_constraint(st, x, st["D"] - 3, mutate) for x in st["nodes"])
        ok = ok and worst < 1e-9
        rows.append(dict(kind="constraint", D=st["D"], var="", order="", mode="state", pair="nodes", worst=f"{worst:.3g}"))
        print(f"D {st['D']:.8g}: the constraint's residual over its largest term, worst node {worst:.1e}")
    for st in sts[:6:2]:
        n3 = st["D"] - 3
        for mode in ("full", "limit", "D3"):
            for xa, xb in PAIRS:
                m = trapezoid_misfit(node_fields(st, xa), node_fields(st, xb), xa, xb, n3, mode, st["mu"])
                rows.append(dict(kind="state", D=st["D"], var="", order="", mode=mode, pair=f"{xa}-{xb}", **{f"mis_{k}": f"{v:.3g}" for k, v in m.items()}))
        rows.append(dict(kind="lead_constraint", D=st["D"], var="", order="", mode="state", pair="nodes", worst=f"{max(lead_constraint(node_fields(st, x), x) for x in st['nodes']):.3g}",
                         at_xi=",".join(f"{lead_constraint(node_fields(st, x), x):.2g}" for x in st["nodes"])))
        rows.append(dict(kind="horizon", D=st["D"], var="", order="", mode="state", pair="xi=1", c_max=f"{np.abs(st['c']).max():.4g}",
                         c_plus_W2_max=f"{np.abs(st['c'] + (math.sqrt(n3) * st['w1']) ** 2).max():.4g}"))
    for var in ("eps", "n3"):
        for order in (1, 2, 3, 4, 5):
            nodes, mu0, c0, W1 = extrapolate_state(sts, order, var)
            for mode in ("limit", "D3"):
                for xa, xb in PAIRS:
                    m = trapezoid_misfit(nodes[xa], nodes[xb], xa, xb, 0.0, mode, mu0)
                    rows.append(dict(kind="extrap", D=3.0, var=var, order=order, mode=mode, pair=f"{xa}-{xb}", **{f"mis_{k}": f"{v:.3g}" for k, v in m.items()}))
            lc = [lead_constraint(nodes[x], x) for x in nodes]
            rows.append(dict(kind="lead_constraint", D=3.0, var=var, order=order, mode="extrap", pair="nodes", worst=f"{max(lc):.3g}", at_xi=",".join(f"{v:.2g}" for v in lc)))
            rows.append(dict(kind="horizon", D=3.0, var=var, order=order, mode="extrap", pair="xi=1", mu=f"{mu0:.8g}", c_max=f"{np.abs(c0).max():.4g}",
                             c_plus_W2_max=f"{np.abs(c0 + W1**2).max():.4g}"))
    head = ["kind", "D", "var", "order", "mode", "pair"]
    cols = head + sorted({k for r in rows for k in r} - set(head))
    with open(out, "w", newline="") as fo:
        wr = csv.DictWriter(fo, cols, restval="")
        wr.writeheader()
        wr.writerows(rows)
    print("wrote", len(rows), "rows to", out)
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------- the figure
def run_graph(out):
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
    from data_graphs import INK_SOFT, SERIES, Svg, axes, caption, footnote, host_specs, legend, marker, callout
    D, Y = delta_table()
    held = [float(d) for d in D[:2]]
    ret = {(f["kind"], f["k"]) for f in retained(delta_fits(D, Y, held, [0.0]))}
    grid = np.linspace(3.0002, 3.03, 400)
    full = [f for f in delta_fits(D, Y, [], list(grid - 3)) if (f["kind"], f["k"]) in ret]
    W, X, PW, PH = 860, 84, 700, 215
    svg = Svg(W)
    y0 = caption(svg, 16, 22, "Toward D = 3 the echo period stays finite; how its slope ends is open",
                 "First solution, solved from D 3.03 down to 3.003 (marks), and the four fits that miss the two lowest D least (curves)")
    pal = [SERIES[1], SERIES[2], SERIES[3], SERIES[4]]
    xm, ym = axes(svg, X, y0 + 10, PW, PH, (3.0, 3.03), (1.84, 2.34), "dimension D", "echo period Δ", xfmt=lambda v: f"{v:.3f}", yfmt=lambda v: f"{v:.2f}")
    names = [f"{'D − 3' if 'n3' in f['kind'] else '√(D − 3)'}, degree {f['k']}" for f in full]
    for j, f in enumerate(full):
        pts = " ".join(f"{xm(g):.1f},{ym(v):.1f}" for g, v in zip(grid, f["pred"]))
        svg.add(f'<polyline points="{pts}" fill="none" stroke="{pal[j % 4]}" stroke-width="1.6"/>')
    for d, y in zip(D, Y):
        marker(svg, "circle", xm(d), ym(y), SERIES[0], f"D {d:.8g}: Δ {y:.10f}")
    callout(svg, xm(D[0]), ym(Y[0]), f"Δ = {Y[0]:.4f} at D = {D[0]:g}", dx=40, dy=30)
    yb = y0 + 10 + PH + 70
    xm2, ym2 = axes(svg, X, yb, PW, PH, (3.0, 3.03), (8.0, 22.0), "dimension D", "dΔ/dD", xfmt=lambda v: f"{v:.3f}", yfmt=lambda v: f"{v:g}")
    for j, f in enumerate(full):
        sl = np.gradient(np.array(f["pred"]), grid)
        pts = " ".join(f"{xm2(g):.1f},{ym2(v):.1f}" for g, v in zip(grid, sl) if 8 <= v <= 22)
        svg.add(f'<polyline points="{pts}" fill="none" stroke="{pal[j % 4]}" stroke-width="1.6"/>')
    mid = (D[1:] + D[:-1]) / 2
    sl = np.diff(Y) / np.diff(D)
    keep = np.diff(D) > 4e-4          # neighbours at least 4e-4 apart: the rows 1e-4 apart carry 1e-5 of Δ's error as slope noise
    for m_, s_ in zip(mid[keep], sl[keep]):
        marker(svg, "circle", xm2(m_), ym2(s_), SERIES[0], f"D {m_:.6f}: slope {s_:.3f}")
    legend(svg, X + PW, y0 + 2, [("solved", SERIES[0])] + [(n, pal[j % 4]) for j, n in enumerate(names)])
    srcs = ["solver/rt/data/rt_values.csv, rt_limit.py delta"]
    height = footnote(svg, srcs, host_specs(), [], yb + PH + 50, "https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(height))
    print("wrote", out, "fits drawn:", names)


# ---------------------------------------------------------------------------------------------------- tables for the note
SCAL_CSV = os.path.join(HERE, "data", "rt_limit_scalings.csv")


def run_summary():
    """Markdown tables of notes/LOW_D_LIMIT.md from rt_limit_fields.csv and rt_limit_scalings.csv."""
    rows = list(csv.DictReader(open(FIELDS_CSV)))
    sc = list(csv.DictReader(open(SCAL_CSV)))
    low = {}
    for r in rows:
        if r["M"] == "96" and abs(float(r["D"]) - 3.003) < 1e-9:
            low[(r["field"], r["xi"])] = r
    names = ["w", "W", "s2", "d2", "s3", "d3", "s4", "d4", "B"]

    def best(field, xi, qty):
        c = [x for x in sc if x["field"] == field and x["xi"] == xi and x["qty"] == qty]
        if not c:
            return None
        return min(c, key=lambda x: max(abs(float(x["miss_3p003"])), abs(float(x["miss_3p0035"]))))

    print("| field | max over t, xi of sup at D 3.003 | at xi | t there | xi = 0 | xi = 1 | best law for sup there: p, held-out misses |")
    print("|---|---|---|---|---|---|---|")
    for nm in names:
        c = [(float(v["sup"]), v["xi"]) for (f, xi), v in low.items() if f == nm and (nm != "B" or xi != "0")]
        top, xi_top = (max(c) if nm != "B" else min(c))
        at0 = low.get((nm, "0")); at1 = low.get((nm, "1"))
        b = best(nm, xi_top, "sup")
        lw = f"{b['law']} p = {b['par_p'] or '-'}: {float(b['miss_3p0035']):+.1e}, {float(b['miss_3p003']):+.1e}" if b else "-"
        print(f"| {nm} | {top:.4g} | {xi_top} | {float(low[(nm, xi_top)]['t_at_sup']):.2f} | {float(at0['sup']):.4g} | {float(at1['sup']):.4g} | {lw} |" if at0 and at1 else
              f"| {nm} | {top:.4g} | {xi_top} | {float(low[(nm, xi_top)]['t_at_sup']):.2f} | {'%.4g' % float(at0['sup']) if at0 else '-'} | {'%.4g' % float(at1['sup']) if at1 else '-'} | {lw} |")
    print()
    print("| quantity | law | exponent p | miss at 3.0035 | miss at 3.003 |")
    print("|---|---|---|---|---|")
    for field, xi, qty in (("w", "1", "l1"), ("w", "0.5", "l1"), ("W", "1", "l1"), ("W", "0.5", "l1"), ("B", "1", "l1"), ("B", "0.3", "sup"), ("mu", "nan", "sup"), ("Delta", "nan", "sup")):
        for x in sc:
            if x["field"] == field and x["xi"] == xi and x["qty"] == qty:
                print(f"| {field}({xi}) {qty} | {x['law']} | {x['par_p'] or '-'} | {float(x['miss_3p0035']):+.1e} | {float(x['miss_3p003']):+.1e} |")
    print()
    print("| D | mu | beta of d2(xi=0) | beta of w(xi=0.5) | beta of s3(xi=0.2) | beta of d4(xi=0.5) |")
    print("|---|---|---|---|---|---|")
    for D in ("3.003", "3.005", "3.01", "3.02", "3.03"):
        g = lambda f, xi: next((float(r["beta"]) for r in rows if r["M"] == "96" and abs(float(r["D"]) - float(D)) < 1e-9 and r["field"] == f and r["xi"] == xi), float("nan"))
        mu = next(float(r["mean"]) for r in rows if r["M"] == "96" and abs(float(r["D"]) - float(D)) < 1e-9 and r["field"] == "mu")
        print(f"| {D} | {mu:.6f} | {g('d2', '0'):.3f} | {g('w', '0.5'):.3f} | {g('s3', '0.2'):.3f} | {g('d4', '0.5'):.3f} |")
    print()
    print("local exponent d ln q / d ln(D - 3) between neighbouring D (F454's: min B 1.4 and B at the horizon 0.7 for D >= 3.04):")
    print()
    print("| D range | B at the horizon (mean over t) | min of B over the nodes and t | w at the horizon (mean) | W = eps w at the horizon | exponent of n3 / B_h |")
    print("|---|---|---|---|---|---|")
    Dset = [3.003, 3.005, 3.01, 3.02, 3.03, 3.04, 3.05]
    q = {}
    for D in Dset:
        Dk = min((float(r["D"]) for r in rows if r["field"] == "B" and r["xi"] == "1"), key=lambda v: abs(v - D))
        pick = lambda f, xi, col: next(float(r[col]) for r in rows if abs(float(r["D"]) - Dk) < 1e-12 and r["field"] == f and r["xi"] == xi)
        mins = min(float(r["inf"]) for r in rows if abs(float(r["D"]) - Dk) < 1e-12 and r["field"] == "B" and r["xi"] != "0")
        q[D] = (Dk - 3, pick("B", "1", "l1"), pick("w", "1", "l1"), pick("W", "1", "l1"), mins)
    for a, b in zip(Dset[:-1], Dset[1:]):
        ln = lambda i: math.log(q[b][i] / q[a][i]) / math.log(q[b][0] / q[a][0])
        print(f"| {q[a][0] + 3:.4f}-{q[b][0] + 3:.4f} | {ln(1):.3f} | {ln(4):.3f} | {ln(2):.3f} | {ln(3):.3f} | {1 - ln(1):.3f} |")
    Ds = [3.003, 3.005, 3.01, 3.02, 3.03]
    e = np.sqrt(np.array(Ds) - 3)
    out = []
    for f, xi in (("d2", "0"), ("w", "0.5"), ("s3", "0.2"), ("d4", "0.5")):
        b = np.array([next(float(r["beta"]) for r in rows if r["M"] == "96" and abs(float(r["D"]) - D) < 1e-9 and r["field"] == f and r["xi"] == xi) for D in Ds])
        q = np.polyfit(e, b, 2)[-1]
        l = np.polyfit(e[:3], b[:3], 1)[-1]
        out.append(f"{f}({xi}): {q:.2f} (quadratic in eps, 5 D) / {l:.2f} (linear, 3 lowest D)")
    print("beta at D = 3 by extrapolation in eps:", "; ".join(out))
    d2, d3 = next(r for r in rows if r["M"] == "96" and r["D"] == "3.003" and r["field"] == "d2" and r["xi"] == "0"), next(r for r in rows if r["M"] == "96" and r["D"] == "3.003" and r["field"] == "d3" and r["xi"] == "0")
    print("d2(t, 0) and d3(t, 0) at D 3.003: sup", d2["sup"], d3["sup"], "mean", d2["mean"], d3["mean"])


def run_turn(mutate=None):
    """The minimum of the first solution's Delta: polynomials through its lowest 3 to 8 points from D 3.001 up, in D - 3 and in sqrt(D - 3)."""
    from mpmath import mp, mpf, matrix, lu_solve, polyroots
    mp.dps = 40
    best = {}
    with open(os.path.join(HERE, "data", "rt_values.csv"), newline="") as f:
        for r in csv.DictReader(f):
            D = mpf(r["D"])
            if r["solution"] == "1" and (D not in best or int(r["M"]) > best[D][0]) and D >= mpf("3.0012" if mutate == "above" else "3.001"):
                best[D] = (int(r["M"]), mpf(r["Delta"]))
    rows = sorted((D - 3, v[1], v[0]) for D, v in best.items())
    for e, d, M in rows[:8]:
        print(f"D {mp.nstr(3 + e, 10):12} Delta {mp.nstr(d, 16):19} M {M}")
    ends = []
    for name, var, back in (("D - 3", lambda e: e, lambda x: x), ("sqrt(D - 3)", mp.sqrt, lambda x: x * x)):
        for k in range(3, 9):
            x = [var(e) for e, _, _ in rows[:k]]
            s = max(x)
            A = matrix(k, k)
            for i in range(k):
                for j in range(k):
                    A[i, j] = (x[i] / s) ** j
            c = lu_solve(A, matrix([d for _, d, _ in rows[:k]]))
            roots = polyroots([c[j] * j for j in range(1, k)][::-1], maxsteps=500, extraprec=200)
            inside = [z.real for z in roots if abs(z.imag) < mpf(10) ** -20 and min(x) / s < z.real < 1]
            mins = [z for z in inside if sum(c[j] * j * (j - 1) * z ** (j - 2) for j in range(2, k)) > 0]
            if len(mins) != 1:
                print(f"turn: FAIL, {len(mins)} minima inside the {k} points in {name}")
                return 1
            D, v = 3 + back(mins[0] * s), sum(c[j] * mins[0] ** j for j in range(k))
            ends.append((D, v))
            low = sum(c[j] * (var(mpf("0.0005")) / s) ** j for j in range(k))
            print(f"through {k} points in {name:12} minimum at D {mp.nstr(D, 9)}, Delta {mp.nstr(v, 8)}; "
                  f"extrapolated Delta(3.0005) {mp.nstr(low, 6)}, Delta(3) {mp.nstr(c[0], 4)}")
    print(f"turn: PASS, D {mp.nstr(min(e[0] for e in ends), 8)} to {mp.nstr(max(e[0] for e in ends), 8)}, "
          f"Delta {mp.nstr(min(e[1] for e in ends), 7)} to {mp.nstr(max(e[1] for e in ends), 7)} (spread over the interpolations)")
    return 0


def run_ident(mutate=None):
    """Delta = 4 pi mu / (1 - (D - 3) <a_h^2 - 1>) (notes/RT_FORMULATION.md section 2), with a_h^2 = 1 / B at the light cone from the
    frame fields, against the state's Delta. <.> is a mean over tau; here over t, which differs by the weight of tau against t at xi = 1,
    so the agreement is to the variation of B_h in t, not to rounding. Exit 1 when it is worse than 3e-3."""
    bad = 0
    for name in ["D3.003", "D3.005", "D3.01", "M96_D3.02", "D3.03999267578125_M96_x0.9", "D3.05"]:
        st = load_state(state_path(name))
        Bh = physical_B(st, mutate)[1.0]
        n3 = st["D"] - 3
        Dl = 4 * np.pi * st["mu"] / (1 - n3 * (np.mean(1 / Bh) - 1))
        rel = abs(Dl / st["Delta"] - 1)
        bad += not rel < 3e-3
        print(f"D {st['D']:.8g}: Delta {st['Delta']:.8f}, from B at the cone {Dl:.8f}, relative difference {rel:.1e}, B_h in t: max/min {Bh.max() / Bh.min():.3f}")
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["eqs", "fields", "laws", "delta", "extrap", "graph", "summary", "ident", "turn"])
    ap.add_argument("args", nargs="*")
    ap.add_argument("-o", dest="o")
    ap.add_argument("--mutate")
    ap.add_argument("--dir")
    a = ap.parse_args()
    STATES_DIR[0] = a.dir
    if a.cmd == "eqs":
        sys.exit(run_eqs())
    if a.cmd == "fields":
        run_fields(a.args, a.o)
    if a.cmd == "laws":
        run_laws(a.args[0], a.o, a.mutate)
    if a.cmd == "ident":
        sys.exit(run_ident(a.mutate))
    if a.cmd == "turn":
        sys.exit(run_turn(a.mutate))
    if a.cmd == "summary":
        run_summary()
    if a.cmd == "graph":
        run_graph(a.o)
    if a.cmd == "extrap":
        sys.exit(run_extrap(a.o, a.mutate))
    if a.cmd == "delta":
        sys.exit(run_delta(a.o, a.mutate))


if __name__ == "__main__":
    main()
