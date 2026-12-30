#!/usr/bin/env python3
"""Convergence of the series solution at finite D (#1329): the coefficients, the constraint, the majorant and the radius.

Scaled system of proof/A_series_convergence.md section 2 (a = e^tau alpha, E = e^-2tau EE, kappa = e^-tau k, S = e^-2tau SS):

    k_n    = sum_j a_(n-j) (theta - 2j) phi_j
    SS_n   = sum_j k_j k_(n-j) + 2e sum_(i+l=n-1) (i+1)(l+1) phi_(i+1) phi_(l+1)
    a_n    = -(1/n) sum_j EE_(n-1-j) a_j
    EE_n   = [SS_n/2 + 2e1 sum_(j<n) EE_j (SS/2 - EE)_(n-1-j)] / (1 + 2e1 (n+1))
    phi_(n+1) = [sum_j a_(n-j) (theta - 1 - 2j) k_j - 2e sum_(j>=1) j EE_(n-j) phi_j] / ((n+1)(1 + e + 2en))

with theta = d/dtau, e1 = e/(1-e). The data a_0, phi_0 are trigonometric polynomials in w = e^(i tau), held as
Laurent polynomials in python-flint balls (acb_poly), so every coefficient is an enclosure.

    python3 proof/check_series_convergence.py coeffs [--N 60] [--prec 256]    constraint residual and root test, one case
    python3 proof/check_series_convergence.py bound  [--N 400]                majorant sequences against the proved class
    python3 proof/check_series_convergence.py all    [--csv FILE] [--svg FILE]  every case; the CSV and SVG of the note
    python3 proof/check_series_convergence.py all --check                     rerun and compare with the stored CSV

Controls (each must exit 1):
    --mutate=momentum  the constraint is tested with 1 + e in place of 1 - e: it no longer vanishes
    --mutate=wave      the term 2e E phi_s of the wave equation is dropped: the momentum constraint no longer vanishes
    --mutate=metric    the quadratic term of the metric equation is dropped: the constraint no longer vanishes
    --mutate=gain      the gain (1 + e + 2en) is replaced by (1 + e): the observed radius falls below the proved one
    --mutate=bound     the radius K is divided by 1000: the observed series exceeds the class
    --mutate=conv      the convolution constant 32 is replaced by 1: the convolution lemma fails
    --mutate=kappa     the weight (n+1)^-3 is replaced by (n+1)^-1: the convolution lemma fails

Needs python-flint (balls, no 80-bit longdouble) and the standard library."""
import argparse
import csv
import math
import os
import sys

from flint import acb, acb_poly, arb, ctx

KAPPA = 32
MUT = ""


class Lau:
    """Laurent polynomial sum_m c_m w^m, w = e^(i tau): coefficients of an acb_poly shifted by off."""

    __slots__ = ("p", "off")

    def __init__(self, p, off):
        self.p = p
        self.off = off

    @staticmethod
    def zero():
        return Lau(acb_poly([0]), 0)

    @staticmethod
    def from_dict(d):
        lo = min(d)
        hi = max(d)
        c = [acb(0)] * (hi - lo + 1)
        for m, v in d.items():
            c[m - lo] = acb(v)
        return Lau(acb_poly(c), lo)

    def __add__(self, o):
        lo = min(self.off, o.off)
        a = self.p.left_shift(self.off - lo)
        b = o.p.left_shift(o.off - lo)
        return Lau(a + b, lo)

    def __sub__(self, o):
        return self + o.scale(-1)

    def __mul__(self, o):
        return Lau(self.p * o.p, self.off + o.off)

    def scale(self, s):
        return Lau(self.p * s, self.off)

    def theta(self, shift=0):
        c = self.p.coeffs()
        return Lau(acb_poly([c[i] * acb(shift, self.off + i) for i in range(len(c))]), self.off)

    def modes(self):
        return list(zip(range(self.off, self.off + self.p.length()), self.p.coeffs()))

    def l1(self):
        return sum((abs(c) for _, c in self.modes()), arb(0))

    def rms(self):
        return sum((abs(c) ** 2 for _, c in self.modes()), arb(0)).sqrt()


def theta_minus(x, w):
    """(theta - w) x for a Laurent polynomial x."""
    c = x.p.coeffs()
    return Lau(acb_poly([c[i] * acb(-w, x.off + i) for i in range(len(c))]), x.off)


def conv(xs, ys, n, lo=0):
    t = Lau.zero()
    for j in range(lo, n + 1):
        t = t + xs[n - j] * ys[j]
    return t


def series(e, a0, phi0, N):
    """Coefficients phi_0..phi_(N+1), a, k, SS, EE of the scaled system, and the constraint residuals."""
    e = arb(e)
    e1 = e / (1 - e)
    phi, a, k, S, E, M = [phi0], [a0], [], [], [], []
    for n in range(N + 1):
        if n >= 1:
            t = Lau.zero()
            for j in range(n):
                t = t + E[n - 1 - j] * a[j]
            a.append(t.scale(arb(-1) / n))
        kn = Lau.zero()
        for j in range(n + 1):
            kn = kn + a[n - j] * theta_minus(phi[j], 2 * j)
        k.append(kn)
        sn = Lau.zero()
        for j in range(n + 1):
            sn = sn + k[j] * k[n - j]
        q = Lau.zero()
        for i in range(n):
            q = q + (phi[i + 1] * phi[n - i]).scale((i + 1) * (n - i))
        S.append(sn + q.scale(2 * e))
        r = Lau.zero()
        if MUT != "metric":
            for j in range(n):
                r = r + E[j] * (S[n - 1 - j].scale(arb(1) / 2) - E[n - 1 - j])
        En = (S[n].scale(arb(1) / 2) + r.scale(2 * e1)).scale(1 / (1 + 2 * e1 * (n + 1)))
        E.append(En)
        t = Lau.zero()
        for j in range(n + 1):
            t = t + a[n - j] * theta_minus(k[j], 1 + 2 * j)
        u = Lau.zero()
        for j in range(1, n + 1):
            u = u + (E[n - j] * phi[j]).scale(j)
        gain = (n + 1) * (1 + e) if MUT == "gain" else (n + 1) * (1 + e + 2 * e * n)
        if MUT == "wave":
            u = Lau.zero()
        phi.append((t - u.scale(2 * e)).scale(1 / gain))
        m = Lau.zero()
        for j in range(n + 1):
            m = m + a[n - j] * theta_minus(E[j], 2 + 2 * j)
        kp = Lau.zero()
        for j in range(n + 1):
            kp = kp + (k[n - j] * phi[j + 1]).scale(j + 1)
        kpe = [None] * (n + 1)
        for mm in range(n + 1):
            kpe[mm] = Lau.zero()
            for j in range(mm + 1):
                kpe[mm] = kpe[mm] + (k[mm - j] * phi[j + 1]).scale(j + 1)
        rhs = kpe[n].scale(1 + e if MUT == "momentum" else 1 - e)
        for j in range(n):
            rhs = rhs + (E[j] * kpe[n - 1 - j]).scale(2 * e)
        M.append(m - rhs)
    return phi, a, k, S, E, M


def fl(x):
    return float(x.upper())


CASES = {
    "cos": ({1: 0.5, -1: 0.5}, {0: 1.0}),
    "mix": ({1: 0.5, -1: 0.5, 2: 0.25j, -2: -0.25j}, {0: 1.0, 1: 0.125, -1: 0.125}),
}
POLE_R = 0.35
POLE_M = 40


def pole_data():
    """phi_0 = sum_m r^|m| w^m (Poisson kernel, strip |Im tau| < ln(1/r)), truncated at |m| <= POLE_M."""
    return {m: POLE_R ** abs(m) for m in range(-POLE_M, POLE_M + 1)}, {0: 1.0}


def case_data(name):
    return pole_data() if name == "pole" else CASES[name]


def strip_sup(d, rho):
    """Rigorous bound of |f| on |Im tau| <= rho for f = sum c_m w^m."""
    return sum(abs(complex(v)) * math.exp(abs(m) * rho) for m, v in d.items())


def ceil_f(x):
    return math.nextafter(float(x), math.inf)


def lemma_conv(nmax=400):
    """sum_j (j+1)^-a (n-j+1)^-b <= KAPPA (n+1)^-min(a,b) for a, b in {2, 3}: the worst ratio over n <= nmax."""
    worst = 0.0
    lift = 1 if MUT == "kappa" else 0
    for a in (2, 3):
        for b in (2, 3):
            for n in range(nmax + 1):
                t = math.fsum((j + 1.0) ** -a * (n - j + 1.0) ** -b for j in range(n + 1))
                worst = max(worst, t * (n + 1.0) ** (min(a, b) + lift) / (1 if MUT == "conv" else KAPPA))
    return worst


def constants(e, A, B, rho0):
    """The numbers of the closing conditions (proof note section 4) and the least K that satisfies them."""
    e1 = e / (1 - e)
    c = 8 + 2 * rho0
    kap = KAPPA
    H0 = 2 * c * A * B
    S0 = H0 * H0
    P0 = S0 / (2 * (1 + 2 * e1))
    R0 = S0 / 2 + P0
    f = 32 * c * c * A * A * B / (1 + e)
    g = 8 * P0 * A
    h = 3 * c * (B * g + A * f)
    s = 2 * (2 * H0 * h + 2 * e * kap * f * f)
    p = s / (2 * e1) + 8 * P0 * R0 if e1 > 0 else 8 * P0 * R0
    rh = s / 2 + p

    def ok(K):
        return all((
            kap * g * f / K <= B * g + A * f,
            kap * h * h / K <= 2 * H0 * h + 2 * e * kap * f * f,
            (4 / K) * (P0 * rh + R0 * p + kap * p * rh / K) <= p / 2,
            g * K >= 2 * (P0 * g + A * p + kap * p * g / K),
            f * K >= (81 * c / (16 * e)) * (g * H0 + A * h + kap * g * h / K) + (27 / 16) * f * (P0 + kap * p / K),
        ))
    lo, hi = 1.0, 2.0
    while not ok(hi):
        lo, hi = hi, hi * 2
        if hi > 1e300:
            raise OverflowError("no K")
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if ok(mid) else (mid, hi)
    return dict(c=c, H0=H0, P0=P0, R0=R0, f=f, g=g, h=h, s=s, p=p, K=ceil_f(hi * (1 + 1e-12)))


def majorant(e, A, B, rho0, N, K=None):
    """The sequences F, G, H, SS, P of the proof, by their recursions with equality, in arb (upper bounds)."""
    e, A, B = arb(e), arb(A), arb(B)
    e1 = e / (1 - e)
    c = 8 + 2 * arb(rho0)
    kap = KAPPA
    F, G, H, S, P = [B], [A], [], [], []
    for n in range(N + 1):
        if n >= 1:
            G.append(sum((P[n - 1 - j] * G[j] for j in range(n)), arb(0)) / n)
        H.append((n + 2) * c * sum((G[n - j] * F[j] for j in range(n + 1)), arb(0)))
        S.append(sum((H[j] * H[n - j] for j in range(n + 1)), arb(0))
                 + 2 * e * sum(((i + 1) * (n - i) * F[i + 1] * F[n - i] for i in range(n)), arb(0)))
        r = sum((P[j] * (S[n - 1 - j] / 2 + P[n - 1 - j]) for j in range(n)), arb(0))
        P.append((S[n] / 2 + 2 * e1 * r) / (1 + 2 * e1 * (n + 1)))
        t = (n + 2) * c * sum((G[n - j] * H[j] for j in range(n + 1)), arb(0))
        u = 2 * e * sum((j * F[j] * P[n - j] for j in range(1, n + 1)), arb(0))
        F.append((t + u) / ((n + 1) * (1 + e + 2 * e * n)))
    return F, G, H, S, P


def class_check(e, A, B, rho0, N, K):
    """Largest ratio (sequence term) / (class bound) over n <= N for the five sequences; <= 1 when the induction holds."""
    k = constants(e, A, B, rho0)
    F, G, H, S, P = majorant(e, A, B, rho0, N)
    Ka = arb(K / 1e4 if MUT == "bound" else K)
    worst = {}
    for name, seq, hat, q, first in (("F", F, k["f"], 3, 1), ("G", G, k["g"], 3, 1), ("H", H, k["h"], 2, 1),
                                     ("S", S, k["s"], 2, 1), ("P", P, k["p"], 3, 1)):
        w = 0.0
        for n in range(first, N + 1):
            bound = arb(hat) * Ka ** (n - 1) / arb(n + 1) ** q
            w = max(w, fl(seq[n] / bound))
        worst[name] = w
    return worst, F


def observed(e, name, N, prec):
    """For the data case: per order n <= N+1 the l1 and rms norms of phi_n, and the relative constraint residual."""
    ctx.prec = prec
    phi0, a0 = case_data(name)
    phi, a, k, S, E, M = series(e, Lau.from_dict(a0), Lau.from_dict(phi0), N)
    rows = []
    for n in range(N + 1):
        rel = M[n].l1() / (E[n].l1() + phi[n + 1].l1())
        rows.append((phi[n].l1(), phi[n].rms(), rel))
    rows.append((phi[N + 1].l1(), phi[N + 1].rms(), arb(0)))
    return rows


HERE = os.path.dirname(os.path.abspath(__file__))
COEFF_CSV = os.path.join(HERE, "series_convergence_coeffs.csv")
RADIUS_CSV = os.path.join(HERE, "series_convergence_radius.csv")
BOUND_CSV = os.path.join(HERE, "series_convergence_bound.csv")
SVG = os.path.join(HERE, "series_convergence.svg")

# (case, e, precisions, orders). The e = 0 row is the control: its root test must grow without bound.
RUNS = [("cos", "1/2", (256, 384), 60), ("cos", "1/4", (256,), 60), ("cos", "1/8", (256,), 60),
        ("cos", "1/16", (256,), 60), ("cos", "1/32", (256,), 60), ("cos", "1/50", (256, 384), 60),
        ("mix", "1/2", (256,), 40), ("mix", "1/50", (256,), 40),
        ("pole", "1/2", (256,), 24), ("pole", "0", (256,), 24)]
BOUND_ONLY = ["1/2", "1/10", "1/50", "1/100", "1/1000", "1/10000"]
GROWTH_MAX = 1.6
RESID_MAX = 1e-40
AGREE_MAX = 1e-40
CONTROL_GROWTH_MIN = 1.6


def e_arb(label):
    if label == "0":
        return arb(0)
    num, den = label.split("/")
    return arb(int(num)) / int(den)


def e_float(label):
    return 0.0 if label == "0" else int(label.split("/")[0]) / int(label.split("/")[1])


def sup_ab(name, rho0):
    phi0, a0 = case_data(name)
    return strip_sup(a0, rho0), strip_sup(phi0, rho0)


RHOS = {"cos": [0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0], "mix": [0.25, 0.5, 0.75, 1.0, 1.5, 2.0],
        "pole": [0.1, 0.2, 0.4, 0.6, 0.8, 1.0]}


def best_radius(name, e):
    """The strip half-width rho0 with the largest proved radius rho0^2 / K, and that radius."""
    best = None
    for rho0 in RHOS[name]:
        A, B = sup_ab(name, rho0)
        K = constants(e, A, B, rho0)["K"]
        R = rho0 * rho0 / K
        if best is None or R > best[0]:
            best = (R, rho0, K, A, B)
    return best


def run_case(job):
    """One data case at one e: coefficient rows, a radius row and the failures."""
    global MUT
    name, label, precs, N, mut = job
    MUT = mut
    fails = []
    e = e_arb(label)
    ef = e_float(label)
    res = {prec: observed(e, name, N, prec) for prec in precs}
    lo, hi = res[precs[0]], res[precs[-1]]
    coeffs = []
    for n in range(N + 2):
        coeffs.append(dict(case=name, e=label, n=n, l1=fl(hi[n][0]), rms=fl(hi[n][1]), resid=fl(hi[n][2])))
        if n <= N and fl(hi[n][2]) > RESID_MAX:
            fails.append(f"{name} e={label}: constraint residual {fl(hi[n][2]):.2e} at n={n}")
    if len(precs) > 1:
        for n in range(N + 2):
            d = fl(abs(lo[n][0] - hi[n][0]) / hi[n][0])
            if d > AGREE_MAX:
                fails.append(f"{name} e={label}: l1 differs by {d:.2e} between {precs[0]} and {precs[-1]} bits at n={n}")
    root = lambda r, n: fl(r) ** (1.0 / n)
    g = root(hi[N][0], N) / root(hi[N // 2][0], N // 2)
    row = dict(case=name, e=label, N=N, precs="/".join(map(str, precs)), root_l1=root(hi[N][0], N),
               root_rms=root(hi[N][1], N), growth=g, rho0="", A="", B="", K="", R_proved="")
    row["R_l1"] = 1 / row["root_l1"]
    if ef > 0:
        if g > GROWTH_MAX:
            fails.append(f"{name} e={label}: root l1^(1/n) grows {g:.3f}-fold from n={N // 2} to n={N}, over {GROWTH_MAX}")
        R, rho0, K, A, B = best_radius(name, ef)
        row.update(rho0=rho0, A=A, B=B, K=K, R_proved=R)
        if not row["R_l1"] >= R:
            fails.append(f"{name} e={label}: observed radius {row['R_l1']:.3e} below the proved {R:.3e}")
        Fm = majorant(ef, A, B, rho0, N)[0]
        for n in range(1, N + 1):
            if not fl(hi[n][0]) <= fl(Fm[n]) * rho0 ** (-2.0 * n):
                fails.append(f"{name} e={label}: ||phi_{n}|| above its majorant")
                break
    elif g < CONTROL_GROWTH_MIN:
        fails.append(f"{name} e=0 control: root grows only {g:.3f}-fold, the series should not converge")
    return coeffs, row, fails


def bound_rows():
    """Proved K and radius against e for the data of cos tau, with the best strip, and the class check."""
    out, fails = [], []
    if lemma_conv() > 1.0:
        fails.append(f"convolution lemma fails: worst ratio {lemma_conv():.3f}")
    for lab in BOUND_ONLY:
        ef = e_float(lab)
        R, rho0, K, A, B = best_radius("cos", ef)
        worst, _ = class_check(ef, A, B, rho0, 200, K)
        for nm, w in worst.items():
            if w > 1.0 + 1e-9:
                fails.append(f"class bound fails for {nm} at e={lab}: ratio {w:.3g}")
        out.append(dict(e=lab, rho0=rho0, A=A, B=B, K=K, R_proved=R, K_times_e=K * ef,
                        worst=max(worst.values())))
    return out, fails


def write_csv(path, rows, cols):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.9e}" if isinstance(v, float) else v) for k, v in r.items()})


COEFF_COLS = ["case", "e", "n", "l1", "rms", "resid"]
RADIUS_COLS = ["case", "e", "N", "precs", "root_l1", "root_rms", "growth", "rho0", "A", "B", "K", "R_proved", "R_l1"]
BOUND_COLS = ["e", "rho0", "A", "B", "K", "R_proved", "K_times_e", "worst"]


def same_csv(path, rows, cols):
    """The stored file against freshly computed rows, numbers to 1e-6 relative."""
    with open(path) as fh:
        old = list(csv.DictReader(fh))
    if len(old) != len(rows):
        return f"{path}: {len(old)} rows stored, {len(rows)} computed"
    for i, (o, r) in enumerate(zip(old, rows)):
        for c in cols:
            a, b = o[c], r[c]
            if isinstance(b, float):
                if abs(float(a) - b) > 1e-6 * max(abs(b), 1e-300) and abs(float(a) - b) > 1e-12 * 0 + 1e-300:
                    return f"{path}: row {i + 1} column {c}: stored {a}, computed {b:.9e}"
            elif str(b) != a:
                return f"{path}: row {i + 1} column {c}: stored {a}, computed {b}"
    return None


def draw(coeffs, radius, bound, path):
    sys.path.insert(0, os.path.join(HERE, "..", "hp"))
    from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, callout, footnote, legend, marker
    W, H = 1240, 480
    svg = Svg(W)
    svg.text(16, 24, "Series in s at finite D: the root test, and the proved against the observed radius", size=15,
             fill=INK_SOFT, weight="bold")
    svg.text(16, 42, "left: |phi_n|_1^(1/n) for phi_0 = cos tau, a_0 = 1; right: radius in X, observed (1/limit of the root) "
             "and proved (rho^2/K)", size=11)
    pw, ph, top = 470, 330, 90
    labs = [r["e"] for r in radius if r["case"] == "cos"]
    pts = {lab: [(c["n"], c["l1"] ** (1.0 / c["n"])) for c in coeffs if c["case"] == "cos" and c["e"] == lab and c["n"] >= 1]
           for lab in labs}
    ys = [y for v in pts.values() for _, y in v]
    xl, yl = axes(svg, 80, top, pw, ph, (0, 62, "lin"), (min(ys) * 0.7, max(ys) * 1.3, "log"), "order n",
                  "|phi_n|_1^(1/n)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for i, lab in enumerate(labs):
        col = SERIES[i % len(SERIES)]
        svg.add('<path d="' + " ".join(("M" if j == 0 else "L") + f"{xl(x):.1f},{yl(y):.1f}" for j, (x, y) in enumerate(pts[lab]))
                + f'" fill="none" stroke="{col}" stroke-width="1.4"/>')
        for x, y in pts[lab][4::6]:
            marker(svg, "circle", xl(x), yl(y), col, f"cos, e = {lab}, n = {x}: {y:.4g}")
    legend(svg, 80 + pw, top - 12, [(f"e = {lab}", SERIES[i % len(SERIES)]) for i, lab in enumerate(labs)])
    x0 = 80 + pw + 110
    es = [e_float(r["e"]) for r in radius if r["case"] == "cos"]
    obs = [r["R_l1"] for r in radius if r["case"] == "cos"]
    be = [e_float(b["e"]) for b in bound]
    bp = [b["R_proved"] for b in bound]
    allv = obs + bp
    xr, yr = axes(svg, x0, top, pw, ph, (min(es + be) * 0.5, 1.0, "log"), (min(allv) / 3, max(allv) * 3, "log"),
                  "e = 1/(D − 2)", "radius in X", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.0e}")
    for lst_x, lst_y, col, nm in ((es, obs, SERIES[0], "observed"), (be, bp, SERIES[1], "proved")):
        srt = sorted(zip(lst_x, lst_y))
        svg.add('<path d="' + " ".join(("M" if j == 0 else "L") + f"{xr(x):.1f},{yr(y):.1f}" for j, (x, y) in enumerate(srt))
                + f'" fill="none" stroke="{col}" stroke-width="1.4"/>')
        for x, y in srt:
            marker(svg, "circle", xr(x), yr(y), col, f"{nm}: e = {x:g}, radius {y:.3e}")
    legend(svg, x0 + pw, top - 12, [("observed, n = 60", SERIES[0]), ("proved", SERIES[1])])
    h = footnote(svg, ["proof/check_series_convergence.py: python-flint balls, 256 and 384 bits",
                       "proof/series_convergence_coeffs.csv, series_convergence_radius.csv, series_convergence_bound.csv"],
                 None, [], top + ph + 60, "github.com/nmoinvaz/choptuik-large-d")
    with open(path, "w") as fh:
        fh.write(svg.finish(max(H, h)))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", nargs="?", default="all", choices=["all", "bound"])
    ap.add_argument("--only", help="run one case, case:e, for example cos:1/2")
    ap.add_argument("--procs", type=int, default=3)
    ap.add_argument("--check", action="store_true", help="rerun and compare with the stored CSVs")
    ap.add_argument("--no-write", action="store_true")
    ap.add_argument("--mutate", default="", choices=["", "momentum", "wave", "metric", "gain", "bound", "conv", "kappa"])
    a = ap.parse_args()
    global MUT
    MUT = a.mutate
    if sys.version_info < (3, 9):
        sys.exit("needs Python 3.9 or later")
    fails = []
    brows, bf = bound_rows()
    fails += bf
    for b in brows:
        print(f"bound e={b['e']:>6s} rho0={b['rho0']} K={b['K']:.4e} K*e={b['K_times_e']:.3e} R={b['R_proved']:.4e} "
              f"worst class ratio {b['worst']:.4f}")
    print(f"convolution lemma: worst ratio {lemma_conv():.4f} (needs <= 1)")
    coeffs, radius = [], []
    if a.cmd == "all":
        jobs = [(n, l, p, N, a.mutate) for n, l, p, N in RUNS]
        if a.only:
            cn, cl = a.only.split(":")
            jobs = [j for j in jobs if j[0] == cn and j[1] == cl]
        if a.procs > 1 and len(jobs) > 1:
            import multiprocessing as mp
            with mp.get_context("spawn").Pool(a.procs) as pool:
                results = pool.map(run_case, jobs, chunksize=1)
        else:
            results = [run_case(j) for j in jobs]
        MUT = a.mutate
        for (c, r, f) in results:
            coeffs += c
            radius.append(r)
            fails += f
            tail = f" K={r['K']:.3e} R_proved={r['R_proved']:.3e}" if r["K"] != "" else " (control)"
            print(f"{r['case']:5s} e={r['e']:5s} N={r['N']} bits={r['precs']} root={r['root_l1']:.4f} "
                  f"growth={r['growth']:.3f} R_obs={r['R_l1']:.3e}{tail}")
    if a.check:
        for path, rows, cols in ((BOUND_CSV, brows, BOUND_COLS), (COEFF_CSV, coeffs, COEFF_COLS),
                                 (RADIUS_CSV, radius, RADIUS_COLS)):
            if rows:
                d = same_csv(path, rows, cols)
                if d:
                    fails.append(d)
    elif a.cmd == "all" and not a.only and not a.no_write and not a.mutate:
        write_csv(BOUND_CSV, brows, BOUND_COLS)
        write_csv(COEFF_CSV, coeffs, COEFF_COLS)
        write_csv(RADIUS_CSV, radius, RADIUS_COLS)
        draw(coeffs, radius, brows, SVG)
    for f in fails:
        print("FAIL", f)
    print("pass" if not fails else f"{len(fails)} failures")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
