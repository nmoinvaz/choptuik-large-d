#!/usr/bin/env python3
"""Form P's family (a Chebyshev series in zeta on the cut plane) refitted with every row of the tables in main, the walk's
newest rows included (#1206). Reuses formula_cut_lowD (rows, error classes, readers) and formula_cut_refit; changes neither.

THE RULES (written before any fit on the new rows; the tables are main 978b84b3, whose delta tables equal 972dbf4b's)
====================================================================================================================
Rows: the 1596 rows of formula_cut_lowD.py with the error class each carries there, plus the walk's W127 to W150 (24 stretched rows,
class str_e320, sigma |e320_estimate|); the row at W150's D is replaced by W150's M' 384 row (class str_M384, sigma the M' 320 -> 384
change), as the rows of W56, W66, W102 and W126 are. 1620 rows. D as each solve read it.
Held out (fixed by D; each set in its own fit, every other row fitted):
  new12  the 12 lowest D of all rows (W139 to W150)
  ho3    of the other rows below D 3.0095, in D order, those with index mod 3 = 2
  hod    P's nine direct rows D 263 to 20000 (reported; not in the selection)
A held-out row's z = (formula - value) / (sigma sqrt(1 + v)), v the held-out fit's own variance.
Cells: K in 56, 64, 72, 80, 88; the cut's end n_s in -8, -10, -12, -14, -16, -18.2, -20, -24 (D = n_s + 2). Fits at 1024 bits.
A cell passes iff (a) the fit of every row holds every row within 3 sigma, (b) ho3 max |z| <= 3.5, (c) new12 max |z| <= 3.5.
Selected: the smallest K with a passing cell; at that K the passing cell with the smallest W = max(max|r|/3, z_ho3/3.5, z_new12/3.5).
If no cell passes, the cell with the smallest W is reported with the rules it misses. Reported, not selecting: hod z, Delta_inf against
the ladder fit (in E), precision (384 bits agree), whether K + 8 at the same n_s passes too. The spread over cells is over every cell
that passes (a), (b), (c): a spread over fit choices, not a bound.
Digits: the smallest d decimals of every coefficient for which the formula, evaluated by the 25-line evaluator, stays within 0.1 sigma of
the unrounded formula at every row, on the rows and on a dense grid of D from 3 to 5e4.

    cd hp && python3 formula_cut_i1206r.py scan  --raw ROOT --out OUT       the scan, the selection, the predictions
    cd hp && python3 formula_cut_i1206r.py pub   --raw ROOT --out OUT       digits, the JSON, the evaluator check, the table by range
    cd hp && python3 formula_cut_i1206r.py controls [--mutate=row5|k56|digit] --raw ROOT      each control exits 1
ROOT: a clone of the raw-data repository with I1206-dh610/step1/tilted_points_a7.csv.
"""
import csv
import json
import math
import os
import sys
from fractions import Fraction

import numpy as np
from flint import arb, arb_mat, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import formula_cut_lowD as L  # noqa: E402
import formula_cut_refit as R  # noqa: E402

DATA = os.path.join(HERE, "data")
KS = (56, 64, 72, 80, 88)
NSS = (-8.0, -10.0, -12.0, -14.0, -16.0, -18.2, -20.0, -24.0)
BAR_ALL, BAR_Z = 3.0, 3.5
HO3_BELOW = 3.0095
NEW12 = 12
PRED_D = ("3.00615625", "3.00609375", "3.00603125", "3.0059375", "3.00471875")
L.LAST_W = 10 ** 9
L.STRETCHED_M384 = L.STRETCHED_M384 + (("stretched_w150s5_mconv.csv", "W150", "3.00621875"),)


def arg(k, d=None):
    return L.arg(k, d)


def build(raw):
    rows, calib = L.build_rows(raw)
    for r in rows:
        r.role = "fit"
    srt = sorted(rows, key=lambda r: r.D)
    assert len({r.D for r in rows}) == len(rows), "two rows share a D"
    for r in srt[:NEW12]:
        r.role = "new12"
    low = [r for r in srt[NEW12:] if r.D < HO3_BELOW]
    for i, r in enumerate(low):
        if i % 3 == 2:
            r.role = "ho3"
    for r in rows:
        if r.group == "direct" and r.D in L.HOD:
            r.role = "hod"
    return rows


class Sub(R.System):
    """the weighted normal equations of every row but `drop`, formed from the full system's by subtracting those rows"""

    def __init__(self, full, drop):
        ctx.prec = full.bits
        self.rows, self.T, self.K, self.bits, self.full = full.rows, full.T, full.K, full.bits, full
        self.drop = list(drop)
        self.use = [i for i in range(len(full.rows)) if i not in set(self.drop)]
        self.Wd = arb_mat([[full.W[a, i] for i in self.drop] for a in range(self.K + 1)])
        N = full.N - self.Wd * self.Wd.transpose()
        self.N = arb_mat([[arb(N[i, j].mid()) for j in range(self.K + 1)] for i in range(self.K + 1)])

    def solve(self, y=None):
        ctx.prec = self.bits
        y = y if y is not None else [r.y for r in self.rows]
        f = self.full
        b = arb_mat([[y[i] / arb(f.rows[i].sigma)] for i in range(len(f.rows))])
        bd = arb_mat([[y[i] / arb(f.rows[i].sigma)] for i in self.drop])
        g = f.W * b - self.Wd * bd
        gm = arb_mat([[arb(g[i, 0].mid())] for i in range(self.K + 1)])
        c = self.N.solve(gm)
        if max(float(c[i, 0].rad()) for i in range(self.K + 1)) > R.RAD_MAX:
            c = self.N.solve(gm, algorithm="precond")
        if max(float(c[i, 0].rad()) for i in range(self.K + 1)) > R.RAD_MAX:
            raise ValueError("ball solve has no digits")
        return [arb(c[i, 0].mid()) for i in range(self.K + 1)]

    def pred_var(self, idx):
        ctx.prec = self.bits
        Ni = self.N.inv()
        Nm = arb_mat([[Ni[a, b].mid() for b in range(self.K + 1)] for a in range(self.K + 1)])
        Wh = arb_mat([[self.T[i][a] / arb(self.rows[i].sigma) for i in idx] for a in range(self.K + 1)])
        Y = Nm * Wh
        return np.array([float(sum((Wh[a, j] * Y[a, j] for a in range(self.K + 1)), arb(0))) for j in range(len(idx))])


ROLES = ("ho3", "new12", "hod")


class Cell2:
    def __init__(self, rows, ns, K, bits=1024):
        self.rows, self.ns, self.K, self.bits = rows, ns, K, bits
        ctx.prec = bits
        self.T = R.basis(rows, ns, K, bits)
        self.sf = R.System(rows, self.T, range(len(rows)), K, bits)
        self.cf = self.sf.solve()
        self.sub = {}
        for role in ROLES:
            ix = [i for i, r in enumerate(rows) if r.role == role]
            s = Sub(self.sf, ix)
            self.sub[role] = (s, s.solve(), ix)

    def z(self, role):
        s, c, ix = self.sub[role]
        return s.resid(c, ix) / np.sqrt(1 + s.pred_var(ix)), ix

    def stats(self, dref, E):
        d = {}
        for role in ROLES:
            z, ix = self.z(role)
            d["z_" + role] = float(np.abs(z).max())
            d["D_" + role] = self.rows[ix[int(np.abs(z).argmax())]].D
        rf = self.sf.resid(self.cf, range(len(self.rows)))
        d["max_r"] = float(np.abs(rf).max())
        d["D_max_r"] = self.rows[int(np.abs(rf).argmax())].D
        d["by_class"] = {g: float(np.abs(rf[[i for i, r in enumerate(self.rows) if r.group == g]]).max()) for g in sorted({r.group for r in self.rows})}
        ctx.prec = self.bits
        d["dinf"] = self.sf.delta_inf(self.cf)
        d["ddinf"] = float(abs(d["dinf"] - dref))
        d["d3"] = sum(self.cf, arb(0))
        d["chi2dof"] = float(np.sum(rf ** 2) / (len(self.rows) - self.K - 1))
        d["formal_dinf"] = self.sf.formal()[1]
        d["a"], d["b"], d["c"] = d["max_r"] <= BAR_ALL, d["z_ho3"] <= BAR_Z, d["z_new12"] <= BAR_Z
        d["pass"] = d["a"] and d["b"] and d["c"]
        d["W"] = max(d["max_r"] / BAR_ALL, d["z_ho3"] / BAR_Z, d["z_new12"] / BAR_Z)
        return d


def precision_ok(rows, ns, K, hi, E):
    """the 384-bit final fit gives Delta_inf to 1e-3 E and every row's value to 1e-3 sigma of the 1024-bit one"""
    try:
        ctx.prec = 384
        T = R.basis(rows, ns, K, 384)
        s = R.System(rows, T, range(len(rows)), K, 384)
        c = s.solve()
        if not s.certified:
            return False
        ctx.prec = 384
        if abs(float(s.delta_inf(c) - hi.sf.delta_inf(hi.cf))) > 1e-3 * E:
            return False
        dv = max(abs(float(s.value(c, i) - hi.sf.value(hi.cf, i))) / r.sigma for i, r in enumerate(rows))
        return dv <= 1e-3
    except (ValueError, ZeroDivisionError):
        return False


def scan(rows, log=print):
    dref, E = L.ladder()
    cells = {}
    for ns in NSS:
        for K in KS:
            c = Cell2(rows, ns, K)
            st = c.stats(dref, E)
            cells[(ns, K)] = dict(cell=c, st=st)
            log(f"  n_s {ns:g} K {K}: max|r| {st['max_r']:.3g} (D {st['D_max_r']:g}), z ho3 {st['z_ho3']:.3g} new12 {st['z_new12']:.3g} hod {st['z_hod']:.3g}, "
                f"dDinf/E {st['ddinf'] / E:.3g}, d3 {st['d3'].mid().str(8, radius=False)}, PASS {st['pass']}, W {st['W']:.3g}", flush=True)
    return cells, dref, E


def choose(cells):
    for K in KS:
        ok = [k for k in cells if k[1] == K and cells[k]["st"]["pass"]]
        if ok:
            return min(ok, key=lambda k: cells[k]["st"]["W"]), True
    return min(cells, key=lambda k: cells[k]["st"]["W"]), False


SCAN_COLS = ["n_s", "K", "max_r_over_sigma", "D_max_r", "z_ho3", "D_ho3", "z_new12", "D_new12", "z_hod", "D_hod", "chi2_per_dof", "Delta_inf_over_E",
             "formal_sigma_Delta_inf", "Delta_3", "a", "b", "c", "PASS", "W", "precision_384_ok", "next_K_passes"]


def write_scan(cells, E, path, prec_ok):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(SCAN_COLS)
        for (ns, K), c in cells.items():
            s = c["st"]
            nxt = cells.get((ns, K + 8))
            w.writerow([ns, K, f"{s['max_r']:.4g}", s["D_max_r"], f"{s['z_ho3']:.4g}", s["D_ho3"], f"{s['z_new12']:.4g}", s["D_new12"], f"{s['z_hod']:.4g}",
                        s["D_hod"], f"{s['chi2dof']:.4g}", f"{s['ddinf'] / E:.4g}", f"{s['formal_dinf']:.4g}", s["d3"].mid().str(15, radius=False),
                        int(s["a"]), int(s["b"]), int(s["c"]), int(s["pass"]), f"{s['W']:.4g}", prec_ok.get((ns, K), ""),
                        int(nxt["st"]["pass"]) if nxt else ""])


def cells_json(cells, path, passing, E):
    out = {}
    for k in passing:
        c, s = cells[k]["cell"], cells[k]["st"]
        ctx.prec = 1024
        out[f"{k[0]:g},{k[1]}"] = dict(n_s=k[0], K=k[1], c=[x.mid().str(60, radius=False) for x in c.cf], Delta_inf=s["dinf"].mid().str(25, radius=False),
                                      Delta_3=s["d3"].mid().str(15, radius=False))
    json.dump(out, open(path, "w"), indent=1)


def predict(cells, sel, passing, path):
    from fractions import Fraction as Fr
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["D", "pred_selected", "min_cells", "max_cells", "spread_cells", "sd_fit_formal", "n_cells", "selected"])
        for Ds in PRED_D:
            Dd = arb(float(Fr(Ds)))
            v = {k: L.formula_at(cells[k]["cell"].cf, k[0], k[1], Dd, 1024) for k in set(passing) | {sel}}
            d = [float(v[k] - v[sel]) for k in passing]
            cell = cells[sel]["cell"]
            T = L.cheb_at_double(Dd, sel[0], sel[1], 1024)
            import formula_cut_score as SC
            sd = SC.sd_fit(cell.sf, cell.sf.N.inv(), T)
            w.writerow([Ds, v[sel].mid().str(15, radius=False), f"{float(v[sel]) + min(d):.12f}", f"{float(v[sel]) + max(d):.12f}", f"{max(d) - min(d):.4g}",
                        f"{sd:.4g}", len(passing), f"n_s {sel[0]:g} K {sel[1]}"])


# ----------------------------------------------------------------------------------------------------------------- publication
from decimal import ROUND_DOWN, ROUND_HALF_EVEN, Decimal, getcontext  # noqa: E402

import delta_formula as DF  # noqa: E402

RANGES = ((3.0, 3.0095), (3.0095, 3.0145), (3.0145, 3.031), (3.031, 3.1), (3.1, 4.0), (4.0, 10.0), (10.0, 30.0), (30.0, 68.0), (68.0, 216.0),
          (216.0, 1e5))
P_JSON = os.path.join(DATA, "formula_cut_refit_ns-18.2_K56_allrows.json")
PUB = os.path.join(DATA, "delta_formula.json")
TENTH = 0.1


def pick_cell(out):
    r = [x for x in csv.DictReader(open(os.path.join(out, "formula_cut_i1206r_scan.csv"))) if x["PASS"] == "1"]
    K = min(int(x["K"]) for x in r)
    x = min((x for x in r if int(x["K"]) == K), key=lambda x: float(x["W"]))
    return float(x["n_s"]), K


def dec_D(r):
    return Decimal(r.Ds) if r.group == "direct" else Decimal(r.D)


def rounded(cs, d, mode=ROUND_HALF_EVEN):
    q = Decimal(1).scaleb(-d)
    return [format(Decimal(c).quantize(q, rounding=mode), "f") for c in cs]


def load_cell(out, ns, K):
    J = json.load(open(os.path.join(out, "formula_cut_i1206r_cells.json")))[f"{ns:g},{K}"]
    return J["c"]


def reference(rows, cs, ns, K):
    """the unrounded formula at every row, in arb at 1024 bits, as Decimals"""
    ctx.prec = 1024
    c = [arb(x) for x in cs]
    return [Decimal(sum((ck * t for ck, t in zip(c, T)), arb(0)).mid().str(70, radius=False)) for T in R.basis(rows, ns, K, 1024)]


def grid_points():
    getcontext().prec = 50
    return [Decimal(3) + Decimal(10) ** (Decimal(-8) + Decimal(k) / 20) for k in range(0, 256)]


def sigma_near(rows, Dg):
    lg = [math.log10(float(r.D) - 3) for r in rows]
    return [rows[min(range(len(rows)), key=lambda i: abs(lg[i] - math.log10(float(D) - 3)))].sigma for D in Dg]


def ratios(F, rows, Dd, ref):
    getcontext().prec = 80
    return np.array([float(abs(DF.delta(Dd[i], F) - ref[i])) / rows[i].sigma for i in range(len(rows))])


def digits_stage(rows, cs, ns, K, out):
    Dd = [dec_D(r) for r in rows]
    ref = reference(rows, cs, ns, K)
    Dg = grid_points()
    refg = reference_grid(Dg, cs, ns, K)
    sg = sigma_near(rows, Dg)
    nss = str(Decimal(ns))
    F0 = dict(n_s=nss, c=cs)
    ev = max(float(abs(DF.delta(Dd[i], F0) - ref[i])) for i in range(0, len(rows), 7))
    print(f"evaluator (decimal, 50 digits) against arb at 1024 bits with the same {len(cs)} 60-digit coefficients, every 7th row: max difference {ev:.3g}")
    res = []
    for d in range(20, 44):
        F = dict(n_s=nss, c=rounded(cs, d))
        r = ratios(F, rows, Dd, ref)
        g = max(float(abs(DF.delta(D, F) - refg[j])) / sg[j] for j, D in enumerate(Dg))
        bound = (K + 1) * 0.5 * 10.0 ** -d / min(x.sigma for x in rows)
        res.append((d, float(r.max()), g, bound))
        print(f"  d {d}: max |rounded - unrounded| / sigma over the {len(rows)} rows {r.max():.3g}, over {len(Dg)} grid points {g:.3g}; "
              f"bound (K+1) 0.5 10^-d / min sigma {bound:.3g}", flush=True)
    ok = [x for x in res if x[1] <= TENTH and x[2] <= TENTH]
    d = ok[0][0]
    with open(os.path.join(out, "formula_cut_i1206r_digits.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["decimals_d", "max_over_rows_in_sigma", "max_over_grid_in_sigma", "bound_in_sigma"])
        for x in res:
            w.writerow([x[0], f"{x[1]:.4g}", f"{x[2]:.4g}", f"{x[3]:.4g}"])
    return d, Dd, ref


def reference_grid(Dg, cs, ns, K):
    ctx.prec = 1024
    c = [arb(x) for x in cs]
    return [Decimal(L.formula_at(c, ns, K, arb(str(D)), 1024).mid().str(70, radius=False)) for D in Dg]


def accuracy_table(rows, Dd, Fpub, Fp, path):
    getcontext().prec = 80
    ys = [Decimal(r.y.mid().str(70, radius=False)) for r in rows]
    new = np.array([float(DF.delta(Dd[i], Fpub) - ys[i]) for i in range(len(rows))])
    old = np.array([float(DF.delta(Dd[i], Fp) - ys[i]) for i in range(len(rows))])
    sg = np.array([r.sigma for r in rows])
    D = np.array([r.D for r in rows])
    out = []
    for lo, hi in RANGES:
        m = (D >= lo) & ((D < hi) | (hi == RANGES[-1][1]))
        if not m.any():
            continue
        out.append(dict(range=f"{lo:g} to {hi:g}", rows=int(m.sum()), new_max_over_sigma=np.abs(new / sg)[m].max(), new_rms_over_sigma=np.sqrt(np.mean((new / sg)[m] ** 2)),
                        new_max_abs=np.abs(new)[m].max(), P_max_over_sigma=np.abs(old / sg)[m].max(), P_rms_over_sigma=np.sqrt(np.mean((old / sg)[m] ** 2)),
                        P_max_abs=np.abs(old)[m].max()))
    if sum(o["rows"] for o in out) != len(rows):
        raise SystemExit("the ranges do not cover every row")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator="\n")
        w.writeheader()
        for o in out:
            w.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in o.items()})
    print("| D range | rows | new max |r|/sigma | new rms | new max |r| | P max |r|/sigma | P rms | P max |r| |\n|---|---|---|---|---|---|---|---|")
    for o in out:
        print(f"| {o['range']} | {o['rows']} | {o['new_max_over_sigma']:.3g} | {o['new_rms_over_sigma']:.3g} | {o['new_max_abs']:.3g} | "
              f"{o['P_max_over_sigma']:.3g} | {o['P_rms_over_sigma']:.3g} | {o['P_max_abs']:.3g} |")
    return out


def pub_stage(rows, out, ns, K):
    cs = load_cell(out, ns, K)
    d, Dd, ref = digits_stage(rows, cs, ns, K, out)
    cr = rounded(cs, d)
    getcontext().prec = 80
    dinf = sum((Decimal(c) * (1 if k % 2 == 0 else -1) for k, c in enumerate(cr)), Decimal(0))
    d3 = sum((Decimal(c) for c in cr), Decimal(0))
    F = dict(form="Delta(D) = sum_k c_k T_k(2 zeta - 1); zeta = u - sqrt(u^2 - 1); u = (2 (D - 2) - (1 + n_s)) / (1 - n_s); D >= 3",
             n_s=str(Decimal(ns)), D_cut=[ns + 2, 3.0], K=K, decimals=d, c=cr, Delta_inf=format(dinf, "f"), Delta_3=format(d3, ".12f"), rows=len(rows),
             data_commit=L.DATA_COMMIT, produced_by="hp/formula_cut_i1206r.py pub (python-flint, 1024 bits), evaluator hp/delta_formula.py",
             command="cd hp && python3 formula_cut_i1206r.py pub --raw RAW --out OUT")
    json.dump(F, open(PUB, "w"), indent=1)
    P = json.load(open(P_JSON))
    Fp = dict(n_s=P["n_s_exact"], c=P["c"])
    print(f"published n_s {ns:g} K {K}, {d} decimals; Delta_inf {F['Delta_inf']}; Delta(3) {F['Delta_3']}; written {PUB}")
    accuracy_table(rows, Dd, F, Fp, os.path.join(out, "formula_cut_i1206r_accuracy.csv"))
    return 0


def controls(rows, out, ns, K, which):
    """each control must fire: exit 1"""
    dref, E = L.ladder()
    sg = np.array([r.sigma for r in rows])
    if which == "row5":
        fit = sorted((r for r in rows if r.role == "fit" and r.D < HO3_BELOW), key=lambda r: r.D)
        r = fit[len(fit) // 2]
        ctx.prec = 256
        r.y = r.y + 5 * arb(r.sigma)
        s = Cell2(rows, ns, K).stats(dref, E)
        print(f"control row5: the row at D {r.D:g} moved by 5 sigma: max|r|/sigma {s['max_r']:.3g} at D {s['D_max_r']:g}; rule (a) {'holds' if s['a'] else 'fails'} (must fail)")
        return 0 if s["a"] else 1
    if which == "k56":
        P = json.load(open(P_JSON))
        Fp = dict(n_s=P["n_s_exact"], c=P["c"])
        getcontext().prec = 80
        r = max(abs(float(DF.delta(dec_D(x), Fp) - Decimal(x.y.mid().str(70, radius=False)))) / x.sigma for x in rows)
        s = Cell2(rows, -18.2, 56).stats(dref, E)
        print(f"control k56: the old K 56 fit (P, n_s -18.2) on the {len(rows)} rows: max|r|/sigma {r:.3g}; refitted: max|r| {s['max_r']:.3g}, z new12 {s['z_new12']:.3g}, "
              f"rules (a) {s['a']} (c) {s['c']} (must fail)")
        return 0 if (r <= BAR_ALL and s["pass"]) else 1
    if which == "digit":
        F = json.load(open(PUB))
        d = F["decimals"]
        cs = load_cell(out, ns, K)
        Dd = [dec_D(x) for x in rows]
        ref = reference(rows, cs, ns, K)
        worst = (0, None)
        fired = 0
        for j in range(len(F["c"])):
            c = list(F["c"])
            c[j] = rounded([c[j]], d - 1, ROUND_DOWN)[0]
            if Decimal(c[j]) == Decimal(F["c"][j]):
                continue
            m = ratios(dict(n_s=F["n_s"], c=c), rows, Dd, ref).max()
            fired += m > TENTH
            worst = max(worst, (m, j))
        print(f"control digit: the last kept digit (decimal {d}) dropped from one coefficient at a time: {fired} of {len(F['c'])} push a row past 0.1 sigma; "
              f"largest {worst[0]:.3g} sigma at c_{worst[1]} (must be above 0.1)")
        return 1 if worst[0] > TENTH else 0
    raise SystemExit("unknown control")


def main():
    cmd = next((a for a in sys.argv[1:] if not a.startswith("-") and a not in (arg("--raw"), arg("--out"), arg("--mutate"), arg("--cell"))), "scan")
    raw, out = L.raw_dir(), os.path.abspath(arg("--out", DATA))
    rows = build(raw)
    print(f"rows: {len(rows)}; " + ", ".join(f"{g} {sum(1 for r in rows if r.group == g)}" for g in ("dd", "direct", "tilt_a7", "tilt_dM", "floor", "tilt_law", "str_e320", "str_M384")))
    print("roles: " + ", ".join(f"{k} {sum(1 for r in rows if r.role == k)}" for k in ("fit", "ho3", "new12", "hod")))
    if cmd == "rows":
        return 0
    if cmd == "scan":
        cells, dref, E = scan(rows)
        sel, passed = choose(cells)
        passing = [k for k in cells if cells[k]["st"]["pass"]]
        prec_ok = {k: int(precision_ok(rows, k[0], k[1], cells[k]["cell"], E)) for k in passing}
        write_scan(cells, E, os.path.join(out, "formula_cut_i1206r_scan.csv"), prec_ok)
        cells_json(cells, os.path.join(out, "formula_cut_i1206r_cells.json"), sorted(set(passing) | {sel}), E)
        predict(cells, sel, passing, os.path.join(out, "formula_cut_i1206r_predict.csv"))
        s = cells[sel]["st"]
        print(f"selected n_s {sel[0]:g} K {sel[1]}, passed {passed}, W {s['W']:.3g}; {len(passing)} cells pass: {passing}")
        print(f"  max|r| {s['max_r']:.3g} at D {s['D_max_r']:g}; z ho3 {s['z_ho3']:.3g} new12 {s['z_new12']:.3g} hod {s['z_hod']:.3g}; Delta_inf - ladder {s['ddinf'] / E:.3g} E; "
              f"Delta(3) {s['d3'].mid().str(10, radius=False)}; by class " + ", ".join(f"{g} {v:.3g}" for g, v in s["by_class"].items()))
        if passing:
            d3 = [float(cells[k]["st"]["d3"]) for k in passing]
            print(f"  Delta(3) over the {len(passing)} passing cells: {min(d3):.6g} to {max(d3):.6g}")
        return 0 if passed else 1
    ns, K = (float(x) for x in arg("--cell").split(",")) if arg("--cell") else pick_cell(out)
    K = int(K)
    if cmd == "pub":
        return pub_stage(rows, out, ns, K)
    if cmd == "controls":
        return controls(rows, out, ns, K, arg("--mutate", "").replace("--mutate=", ""))
    raise SystemExit(f"unknown command {cmd}")


if __name__ == "__main__":
    sys.exit(main())
