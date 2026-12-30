#!/usr/bin/env python3
"""ring_end_waves.py: where does growth of a wave with l lobes end, from the two closed rays alone? (#1335; notes/RING_END.md section 3)

A wave with l lobes across circles at the ring of solution 1.  Its eigenvalue over a half echo is
    lambda = exp(n T/2) exp(-i L S) exp(-i (m + 1/2) theta),     L = l + (n - 1)/2,
S the angle turned per half echo (radians; the action of a null ray, which is minus the angle turned), theta = arccos(tr/2) the angle of the
linearized return map, T the half echo in tau, m = 0 the leading wave.  Below the merger the two rings are real, and above it they are a
complex pair.  Both S and tr are series in sigma = +-sqrt(D_end - D), the unstable ring at +sigma and the stable one at -sigma, so
    g = (S_u - S_s)/2 = sigma^3 P(u),     (tr_s + tr_u)/2 - 2 = u E1(u),     (tr_u - tr_s)/(2 sigma) = Q(u),     u = D_end - D,
and above the merger sigma = i sqrt(D - D_end).  Everything is fitted to rings below the merger.  No wave enters.

    ring_end_waves.py planted [--mutate=halve|nozp|flip]   exact resonances of a quantum cubic (plus quartic) oscillator against the same formula
    ring_end_waves.py predict RINGS.csv --rates=CSV ...    the ends and the rates of the formula from a table of rings

Float64.  The planted check solves a complex-scaled oscillator in a harmonic basis (numpy, complex128).
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate")
FAILS = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}  {detail}", flush=True)
    if not ok:
        FAILS.append(name)


def finish():
    print("exit", 1 if FAILS else 0, "failed:", FAILS if FAILS else "none")
    sys.exit(1 if FAILS else 0)


def pfit(x, y, deg):
    import la
    x = np.asarray(x, float)
    return la.polyfit(x, np.asarray(y, float), deg)


def sfit(u, y, power, deg):
    """the coefficients, highest power first, of c(u) with y = u^power c(u) and c a polynomial of degree deg: a least-squares fit of y itself on the columns u^(power + k),
    so a point near u = 0 counts as much as its (small) y says, not as much as y / u^power would"""
    import la
    u = np.asarray(u, float)
    A = np.stack(la.fpow_columns(u, [power + k for k in range(deg + 1)]), axis=1)
    return la.lstsq(A, np.asarray(y, float), cov=False).x[::-1]


# ------------------------------------------------------------------------------------------------------------------------ the model
class Model:
    """series in u = D_end - D of the pair, fitted below the merger.  deg = (dP, dE, dQ): degrees of P, E1 and Q in u"""

    def __init__(self, D, Ss, Su, ts, tu, Dend, deg=(1, 1, 1)):
        D, Ss, Su, ts, tu = (np.asarray(v, float) for v in (D, Ss, Su, ts, tu))
        u = Dend - D
        assert (u > 0).all(), "rings must lie below the merger"
        s = np.sqrt(u)
        self.Dend, self.deg = Dend, deg
        self.P = sfit(u, (Su - Ss) / 2, 1.5, deg[0])
        self.E1 = sfit(u, (ts + tu) / 2 - 2, 1.0, deg[1])
        self.Q = sfit(u, (tu - ts) / 2, 0.5, deg[2])

    def log_extra(self, eps, L, m=0, mut=None):
        """ln |lambda| per half echo minus n T/2, at D = D_end + eps, eps > 0: -L Im-part of g plus the zero-point part"""
        sc = 1j * np.sqrt(eps)
        P, E1, Q = np.polyval(self.P, -eps), np.polyval(self.E1, -eps), np.polyval(self.Q, -eps)
        gc = sc ** 3 * P
        trc = 2 - eps * E1 + sc * Q
        th = np.arccos(trc / 2 + 0j)
        if th.real < 0:
            th = -th
        Sfac = 0.5 if mut == "halve" else 1.0
        zp = 0.0 if mut == "nozp" else 1.0
        if mut == "flip":
            zp = -1.0
        return float(np.real(-1j * (Sfac * L * gc + zp * (m + 0.5) * th)))


# ------------------------------------------------------------------------------------------------------- planted quantum oscillator
def planted_potential(a, b, c4, eps):
    """V(q) = -a eps q - b q^3/3 + c4 q^4/4, H = p^2/2 + V, flow time 1 per half echo"""
    return lambda q: -a * eps * q - b * q ** 3 / 3 + c4 * q ** 4 / 4


def planted_rings(a, b, c4, eps):
    """equilibria of V at eps < 0: the two real roots of -a eps - b q^2 + c4 q^3 nearest zero, stable (V'' > 0) first"""
    r = np.roots([c4, -b, 0.0, -a * eps])
    r = r[np.abs(r.imag) < 1e-12].real
    r = r[np.argsort(np.abs(r))[:2]]
    V = planted_potential(a, b, c4, eps)
    d2 = lambda q: -2 * b * q + 3 * c4 * q ** 2
    st = [q for q in r if d2(q) > 0][0]
    un = [q for q in r if d2(q) < 0][0]
    return st, un, V, d2


def planted_table(a, b, c4, Dend, Ds):
    rows = []
    for D in Ds:
        st, un, V, d2 = planted_rings(a, b, c4, D - Dend)
        rows.append((D, V(st), V(un), 2 * np.cos(np.sqrt(d2(st))), 2 * np.cosh(np.sqrt(-d2(un)))))
    return np.array(rows).T


def resonance(a, b, c4, eps, L, guess, N=240, Om=None, theta=0.3):
    """the complex-scaled eigenvalue of H = p^2/2 + V(q), hbar = 1/L, nearest guess (basis: harmonic oscillator of frequency Om)"""
    hb = 1.0 / L
    Om = Om or 30.0
    ad = np.diag(np.sqrt(np.arange(1, N)), -1)
    A = ad.T
    X = np.sqrt(hb / (2 * Om)) * (A + ad)
    Pm = 1j * np.sqrt(hb * Om / 2) * (ad - A)
    ph = np.exp(1j * theta)
    Xs = ph * X
    X3 = Xs @ Xs @ Xs
    H = np.exp(-2j * theta) * (Pm @ Pm) / 2 - a * eps * Xs - b * X3 / 3 + c4 * (X3 @ Xs) / 4
    w = np.linalg.eigvals(H[: N - 20, : N - 20])
    return w[np.argmin(np.abs(w - guess))]


def cmd_planted():
    a, b, c4, Dend = 8.16, 16.2, 12.0, 3.4625
    Ds = np.linspace(3.38, 3.455, 9)
    D, Ss, Su, ts, tu = planted_table(a, b, c4, Dend, Ds)
    mut = MUT
    mod = Model(D, Ss, Su, ts, tu, Dend, deg=(1, 1, 1))
    worst, rows = 0.0, []
    for eps in (0.01, 0.02, 0.04, 0.06):
        for L in (8, 16, 32, 64, 128):
            V = planted_potential(a, b, c4, eps)
            f = mod.log_extra(eps, L, 0, mut)
            # leading guess: V at the complex fixed point and the zero-point energy
            r = np.roots([c4, -b, 0.0, -a * eps])
            qc = [q for q in r if q.imag > 1e-12][0]
            g0 = V(qc) + 0.5 * np.sqrt(-2 * b * qc + 3 * c4 * qc ** 2 + 0j) / L
            ex = [resonance(a, b, c4, eps, L, g0, N=n, theta=th) for n, th in ((240, 0.45), (320, 0.4))]
            err_ex = abs(ex[0] - ex[1])
            lam = L * ex[1].imag
            rows.append((eps, L, f, lam, err_ex * L))
            if abs(lam) > 0.05:
                worst = max(worst, abs(f - lam) / abs(lam))
    print("eps   L     formula   exact     |exact(N,theta) spread|*L")
    for r in rows:
        print("%.3f %4d  %9.4f %9.4f  %.1e" % r)
    big = max(r[4] for r in rows)
    check("exact resonances agree between basis sizes and scaling angles", big < 1e-3, f"largest L spread {big:.1e} (bar 1e-3)")
    check("formula within 25 % of the exact ln|lambda| where it exceeds 0.05", worst < 0.25, f"worst {worst:.3f}")
    finish()


# ------------------------------------------------------------------------------------------------------------------ rings from files
def read_rings(files, dirs):
    """pairs of closed rays below the merger from `ring_end.py track` or `light_rays.py rings` files: rows (D, S_s, S_u, tr_s, tr_u, Delta, name), S the angle turned per half echo.
    Delta comes from the sample (om) found as NAME.npz in dirs"""
    rows = {}
    for f in files:
        for r in csv.DictReader(open(f)):
            if r["kind"] not in ("stable", "unstable") or ("sampling" in r and r["sampling"] != KW.get("sampling", "nq160")):
                continue
            rows.setdefault(r["state"], {})[r["kind"]] = (float(r["D"]), 2 * np.pi * float(r["turns"]), float(r["trace"]), float(r["det"]))
    out = []
    for name, d in sorted(rows.items(), key=lambda kv: next(iter(kv[1].values()))[0]):
        if len(d) < 2:
            continue
        path = next((os.path.join(x, name + ".npz") for x in dirs if os.path.exists(os.path.join(x, name + ".npz"))), None)
        z = np.load(path) if path else None
        Delta = 2 * np.pi / float(z["om"]) if z is not None and not ("gauge" in z.files and str(z["gauge"]) == "rt") else float("nan")
        s, u = d["stable"], d["unstable"]
        out.append((s[0], s[1], u[1], s[2], u[2], Delta, name, max(abs(s[3] - 1), abs(u[3] - 1))))
    return out


def merger_from(D, Ss, Su, ts, tu, deg=1):
    """D_end from the combinations of the pair that are analytic in D across the end: A = ((tr_u - tr_s) / 2)^2 = u Q^2, B = (tr_s + tr_u) / 2 - 2 = u E1 and C = g^(2/3), g = (S_u - S_s) / 2
    (u = D_end - D).  Each polynomial of degree deg in D has its zero above the last D (the single traces carry a u^(3/2) term and are not fitted)"""
    D = np.asarray(D, float); ts, tu, Ss, Su = (np.asarray(v, float) for v in (ts, tu, Ss, Su))
    res = {}
    for key, y in (("tr_diff", ((tu - ts) / 2) ** 2), ("tr_sum", (ts + tu) / 2 - 2), ("angle", ((Su - Ss) / 2) ** (2 / 3))):
        c = pfit(D - D.mean(), y, deg)
        z = np.roots(c); z = z[np.abs(z.imag) < 1e-12].real
        z = z[z + D.mean() > D.max()] if len(z) else z
        res[key] = float(z.min() + D.mean()) if len(z) else float("nan")
    return res


def predict_curve(mod, Delta_fn, D, l, Lkind="half", mut=None):
    n = D - 2
    L = {"half": l + (n - 1) / 2, "l": l, "sqrt": np.sqrt(l * (l + n - 1))}[Lkind]
    return n / 2 + mod.log_extra(D - mod.Dend, L, 0, mut) / (Delta_fn(D) / 2)


def zero_of(mod, Delta_fn, l, Lkind, mut=None, hi=0.2):
    """first D above D_end at which the formula's rate crosses zero, from a scan of 400 points up to D_end + hi and then brentq; nan if none"""
    from scipy.optimize import brentq
    f = lambda D: predict_curve(mod, Delta_fn, D, l, Lkind, mut)
    g = mod.Dend + np.geomspace(1e-6, hi, 400); v = np.array([f(x) for x in g])
    k = np.flatnonzero(np.isfinite(v[:-1]) & np.isfinite(v[1:]) & (v[:-1] * v[1:] < 0))
    return brentq(f, g[k[0]], g[k[0] + 1], xtol=1e-10) if len(k) else float("nan")


def cmd_predict():
    """ring_end_waves.py predict RINGS.csv ... --dirs=DIR,DIR [--lo=D] [--hi=D] [--Dend=trace|angle|VALUE] [--deg=1,1,1] [--rates=CSV --zeros=CSV] [--out=ring_end_waves.csv --out_ends=ring_end_waves_ends.csv]:
    the formula's ends, and with --rates the formula's Re lambda against every row of the rates table (--out) and the ends against the zeros table (--out_ends)"""
    rows = read_rings(ARGS[1:], KW["dirs"].split(","))
    lo, hi = float(KW.get("lo", 3.40)), float(KW.get("hi", 9))
    rows = [r for r in rows if lo <= r[0] <= hi]
    D, Ss, Su, ts, tu, De = (np.array([r[i] for r in rows]) for i in range(6))
    Dd, Dl = [D[np.isfinite(De)]], [De[np.isfinite(De)]]
    for f in KW.get("walk", "").split(","):
        if f:
            w = list(csv.DictReader(open(f))); Dd.append(np.array([float(r["D"]) for r in w])); Dl.append(np.array([float(r["Delta"]) for r in w]))
    Dd, Dl = np.concatenate(Dd), np.concatenate(Dl)
    print(f"{len(rows)} ring pairs, D {D.min():.5f} to {D.max():.5f}; worst |det - 1| {max(r[7] for r in rows):.1e}")
    for r in rows:
        print(f"  {r[6]}  D {r[0]:.6f}  turns {r[1] / 2 / np.pi:.5f} {r[2] / 2 / np.pi:.5f}  trace {r[3]:+.4f} {r[4]:+.4f}")
    Dfit = pfit(Dd - 3.45, Dl, 2)
    print(f"Delta(D): {len(Dd)} values, fit residual {np.abs(np.polyval(Dfit, Dd - 3.45) - Dl).max():.1e}")
    Delta_fn = lambda x: np.polyval(Dfit, x - 3.45)
    mer = merger_from(D, Ss, Su, ts, tu, int(KW.get("mdeg", 1)))
    print("merger from the traces and the angle difference:", {k: round(v, 5) for k, v in mer.items()})
    sel = KW.get("Dend", "trace")
    Dend = float(np.nanmean([mer["tr_diff"], mer["tr_sum"]])) if sel == "trace" else mer["angle"] if sel == "angle" else float(sel)
    deg = tuple(int(v) for v in KW.get("deg", "1,1,1").split(","))
    use = D < Dend - 1e-4
    mod = Model(D[use], Ss[use], Su[use], ts[use], tu[use], Dend, deg=deg)
    print(f"D_end {Dend:.5f} ({sel}); P {mod.P}, E1 {mod.E1}, Q {mod.Q}; {use.sum()} pairs used")
    ls = (8, 16, 32, 64, 128)
    zs = {k: [zero_of(mod, Delta_fn, l, k, MUT) for l in ls] for k in ("half", "l", "sqrt")}
    print("formula's ends D_zero (distance from D_end in brackets) for l =", ls)
    for k, v in zs.items():
        print(f"  L = {k:5s}", "  ".join(f"{z:.5f} ({z - Dend:.5f})" for z in v))
    if "rates" in KW:
        z = {int(r["l"]): float(r["D_end"]) for r in csv.DictReader(open(KW["zeros"]))}
        for k in ("half", "l", "sqrt"):
            print(f"  L = {k:5s} ends against the table, relative to D_end:", "  ".join(f"{(zs[k][i] - Dend) / (z[l] - Dend) - 1:+.3f}" for i, l in enumerate(ls)))
        print("l  D  N  table_re  formula_re  difference")
        miss_b, out_rows = {}, []
        for r in csv.DictReader(open(KW["rates"])):
            l, Dr = int(r["l"]), float(r["D"])
            if Dr > Dend + 1e-4:
                f = predict_curve(mod, Delta_fn, Dr, l, "half", MUT)
                print(f"{l:4d} {Dr:.6f} {r['N']:>5s} {float(r['re']):+.5f} {f:+.5f} {f - float(r['re']):+.5f}")
                out_rows.append([l, f"{Dr:.6f}", r["N"], f"{float(r['re']):.6f}", f"{f:.6f}", f"{f - float(r['re']):.6f}"])
                if Dr - Dend <= 0.05:
                    miss_b[l] = max(miss_b.get(l, 0.0), abs(f - float(r["re"])))
        dist_f = np.array([v - Dend for v in zs["half"]]); dist_t = np.array([z[l] - Dend for l in ls]); Lh = np.array(ls) + (mod.Dend - 2 - 1) / 2
        print("local exponent d ln eps / d ln L between neighbouring l, formula:", np.round(np.diff(np.log(dist_f)) / np.diff(np.log(Lh)), 3), " table:", np.round(np.diff(np.log(dist_t)) / np.diff(np.log(Lh)), 3))
        rel = [(zs["half"][i] - Dend) / (z[l] - Dend) - 1 for i, l in enumerate(ls)]
        ok_a = all(abs(v) < (0.15 if l == 8 else 0.10) for v, l in zip(rel, ls))
        for key, hdr, rws in (("out", ["l", "D", "N", "table_re", "formula_re", "difference"], out_rows),
                              ("out_ends", ["l", "D_end_merger", "D_zero_table", "D_zero_formula", "relative_distance_miss"], [[l, f"{Dend:.6f}", f"{z[l]:.6f}", f"{zs['half'][i]:.6f}", f"{rel[i]:.6f}"] for i, l in enumerate(ls)])):
            if key in KW:
                with open(KW[key], "w", newline="") as fh:
                    w = csv.writer(fh, lineterminator="\n"); w.writerow(hdr); w.writerows(rws)
        print("bar (a), ends within 10 % (15 % at l = 8):", "met" if ok_a else "MISSED", " ".join(f"{l}:{v:+.3f}" for l, v in zip(ls, rel)))
        print("bar (b), |Re lambda difference| < 0.03 at D - D_end <= 0.05, largest per l:", " ".join(f"{l}:{miss_b[l]:.4f}{'' if miss_b[l] < 0.03 else '*'}" for l in sorted(miss_b)), "(* misses)")
        sys.exit(0 if ok_a else 1)


cmds = {"planted": cmd_planted, "predict": cmd_predict}

if __name__ == "__main__":
    if not ARGS or ARGS[0] not in cmds:
        print(__doc__)
        sys.exit(2)
    cmds[ARGS[0]]()
